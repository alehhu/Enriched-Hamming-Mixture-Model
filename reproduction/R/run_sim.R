# =============================================================================
# run_sim.R: one replicate of a simulation study of Leone's thesis: generate the
# data set, fit it, and append one row with the results.
#
# Usage (from reproduction/, in a terminal):
#   Rscript R/run_sim.R <design> <scenario> <seed> [method] [burnin] [iter]
#   design   model1   (sec. 3.2, Tables 3.1-3.2); scenario 1, 2 or 3
#            network  (sec. 3.2.1, Figures 3.8-3.10); scenario = edge probability q
#                     (the thesis uses 0, 0.15, 0.3, 0.5)
#            model23  (sec. 3.2, Table 3.3); scenario = sigma (0.3, 0.4 or 0.5): K = 3
#                     clusters of two inner groups of 50, p = 15, centre of cluster k = category k
#   seed     replicate number: the seed of the data generation
#   method   ehamm   E-HaMM, collapsed sampler with split-merge (default)
#            hmm     the same sampler with one inner group per cluster (Lambda_S ~ 0),
#                    i.e. the Hamming mixture model
#            kmodes  K-modes with the true K (klaR::kmodes), a heuristic competitor
#            m2t<tau>  Model 2 (hierarchical centres, inner centres c_ms ~ Hamming(zeta_m, tau)
#                    summed out), e.g. m2t0.05
#            m3small Model 3 (hierarchical centres, shared scales) for tau <= 0.05: then
#                    e^{-1/tau} < 2e-9, every inner centre equals zeta_m and the inner groups
#                    of a cluster share centre and scales, so the outer posterior is that
#                    of the HMM (same sampler as method hmm)
#   burnin, iter  default 5000 and 15000 (20,000 iterations in all, as in sec. 3.2)
#   Example: Rscript R/run_sim.R model1 2 7
#
# Priors (sec. 3.2): Lambda_M = 5, Lambda_S = 3, gamma_M = gamma_S = 0.2; HIG
# (v, w) = (4.5, 0.25) for m = 4 categories (v counts matches, w mismatches).
# Start: random, 8 outer clusters x 4 inner groups, as in Leone's scripts.
# Point estimate: minVI on the outer allocations.
#
# Output: one row appended to simulations/output/<design>.csv, and the estimated
# partition and the trace of K in simulations/output/runs/.
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)        # like sys.argv[1:]
design <- args[1]; scenario <- args[2]; seed <- as.integer(args[3])
method <- if (length(args) >= 4) args[4] else "ehamm"
burnin <- if (length(args) >= 5) as.integer(args[5]) else 5000L
iter   <- if (length(args) >= 6) as.integer(args[6]) else 15000L
suppressMessages({library(mcclust); library(mcclust.ext)})
source("R/generators.R")

# ---- 1. Data ------------------------------------------------------------------------
m_cat <- 4
if (design == "model1") {
  s <- model1_scenario(scenario)
  dat <- gen_enriched(s$K, s$S, s$p, s$nj, m_cat, s$sigma, seed)
} else if (design == "network") {
  dat <- gen_network(as.numeric(scenario), seed)
} else if (design == "model23") {
  sg <- as.numeric(scenario)
  dat <- gen_enriched(3, c(2, 2, 2), 15, rep(50, 6), m_cat, rep(sg, 6), seed)
} else stop("design must be model1, network or model23")
Y <- dat$Y; truth <- dat$outer; n <- nrow(Y); p <- ncol(Y)
K_true <- length(unique(truth))

# ---- 2. Fit --------------------------------------------------------------------------
t0 <- Sys.time()
if (method == "kmodes") {
  set.seed(seed)
  cl <- klaR::kmodes(Y, modes = K_true)$cluster   # K-modes is told the true K
  Ktrace <- NA; Gtrace <- NA
} else {
  suppressMessages(Rcpp::sourceCpp("src/ehamm_collapsed.cpp"))   # defines ehamm_collapsed()
  one_group <- method %in% c("hmm", "m3small")
  LambdaS <- if (one_group) 1e-8 else 3           # Lambda_S ~ 0: one inner group per cluster
  tau <- if (startsWith(method, "m2t")) as.numeric(sub("m2t", "", method)) else 0   # 0 = Model 1
  set.seed(seed)
  z0 <- sample(8, n, replace = TRUE)
  l0 <- if (one_group) rep(1L, n) else sample(4, n, replace = TRUE)
  fit <- ehamm_collapsed(Y, dat$m, rep(4.5, p), rep(0.25, p), 5, 0.2, LambdaS, 0.2,
                         as.integer(z0), as.integer(l0), burnin + iter, burnin, 1L, 3L, 3L,
                         tau = tau)
  # minVI on at most 2000 evenly spaced draws
  keep <- unique(round(seq(1, nrow(fit$z), length.out = min(2000, nrow(fit$z)))))
  cl <- minVI(comp.psm(fit$z[keep, ]))$cl
  Ktrace <- fit$K; Gtrace <- fit$G
}
sec <- as.numeric(Sys.time() - t0, units = "secs")

# ---- 3. Save ---------------------------------------------------------------------------
outdir <- "simulations/output"; dir.create(file.path(outdir, "runs"), recursive = TRUE, showWarnings = FALSE)
pk <- if (all(is.na(Ktrace))) NA else table(Ktrace) / length(Ktrace)
row <- data.frame(design = design, scenario = scenario, seed = seed, method = method,
                  burnin = burnin, iter = iter, K_true = K_true, K_minVI = length(unique(cl)),
                  K_mode = if (all(is.na(pk))) NA else as.integer(names(which.max(pk))),
                  P_Kmode = if (all(is.na(pk))) NA else round(max(pk), 3),
                  ARI = round(arandi(cl, truth), 4), Rand = round(arandi(cl, truth, adjust = FALSE), 4),
                  mean_G = if (all(is.na(Gtrace))) NA else round(mean(Gtrace), 2), sec = round(sec))
out <- file.path(outdir, paste0(design, ".csv"))
write.table(row, out, sep = ",", append = file.exists(out), col.names = !file.exists(out), row.names = FALSE)
saveRDS(list(cl = cl, K = Ktrace, truth = truth),
        file.path(outdir, "runs", sprintf("%s_%s_%s_seed%d.rds", design, scenario, method, seed)))
print(row)
