# =============================================================================
# run_collapsed.R: one chain of the COLLAPSED E-HaMM sampler with split-merge
# moves (ehamm_collapsed.cpp) on a real data set, then the point estimates,
# their ARI, and the results saved to disk.
#
# "Collapsed": the centres, dispersions and weights are integrated out, so the
# chain moves only on the allocations (outer cluster z, inner group l). Split-
# merge moves propose to split one cluster in two or merge two, which lets the
# chain change K in one step. The sampler is checked against the exact
# posterior on small data by tests/test_exact.R.
#
# Usage (from a terminal):
#   Rscript run_collapsed.R <data> <init> <seed> <burnin> <iter> [LambdaS] [gammaS] [n_sm]
#   data: lbp, lbp_swap, lbpv<v>w<w>, usps5, usps5_swap or usps5v<v>w<w> (see R/datasets.R)
#   init: random (8 outer x 4 inner, random allocations, as the conditional runs),
#         one (a single outer cluster with a single inner group), truth (the true
#         classes, one inner group each; a diagnostic only)
#   LambdaS, gammaS: inner prior (default 3 and 0.2247071, as in the thesis)
#   n_sm: split-merge attempts per level and iteration (default 3; 0 = Gibbs only)
#   Run from reproduction/, e.g.: Rscript R/run_collapsed.R lbp_swap random 1 5000 20000
# Saves <exp>/output/collapsed_<data>_<init>_seed<seed>[_sm<n_sm>].rds and appends a
# row to <exp>/output/collapsed.csv, where <exp> is lbp or usps.
# =============================================================================

# ---- 1. Arguments, data, prior -------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)          # like sys.argv[1:]
name <- args[1]; init <- args[2]; seed <- as.integer(args[3])
burnin <- as.integer(args[4]); iter <- as.integer(args[5])
source("R/datasets.R")                            # defines load_ds()
outdir <- if (startsWith(name, "usps")) "usps/output" else "lbp/output"   # where results go
d <- load_ds(name)                                # list with Y, m, truth, v, w, LambdaM, gammaM
# Inner-level prior: from the command line if given, otherwise the thesis values.
LambdaS <- if (length(args) >= 6) as.numeric(args[6]) else 3
gammaS  <- if (length(args) >= 7) as.numeric(args[7]) else 0.2247071
n_sm    <- if (length(args) >= 8) as.integer(args[8]) else 3L    # 3L is the integer 3
# Compile the C++ sampler; this defines the R function ehamm_collapsed().
suppressMessages(Rcpp::sourceCpp("src/ehamm_collapsed.cpp"))
# mcclust: comp.psm, arandi; mcclust.ext: minVI, minbinder.ext.
suppressMessages({library(mcclust); library(mcclust.ext)})

# ---- 2. Starting partition ------------------------------------------------------
n <- nrow(d$Y)
set.seed(seed)
if (init == "random") {
  z0 <- sample(8, n, replace = TRUE); l0 <- sample(4, n, replace = TRUE)   # random labels 1..8 and 1..4
} else if (init == "one") {
  z0 <- rep(1L, n); l0 <- rep(1L, n)                                     # everybody together
} else if (init == "truth") {
  z0 <- as.integer(factor(d$truth)); l0 <- rep(1L, n)                    # start from the true classes
} else stop("init must be random, one or truth")
# sprintf works like Python's "%"-formatting; cat prints without quotes.
cat(sprintf("%s: n = %d, p = %d; LambdaM = %g, gammaM = %.4f, LambdaS = %g, gammaS = %.4f; init %s, seed %d, %d split-merge per level\n",
            name, n, ncol(d$Y), d$LambdaM, d$gammaM, LambdaS, gammaS, init, seed, n_sm))

# ---- 3. Run the chain -----------------------------------------------------------
# Arguments: data, levels, HIG prior, outer prior, inner prior, start, total
# iterations, burn-in, thinning (1 = keep every iteration), split-merge
# attempts at the inner and at the outer level.
t0 <- Sys.time()
fit <- ehamm_collapsed(d$Y, d$m, d$v, d$w, d$LambdaM, d$gammaM, LambdaS, gammaS,
                       as.integer(z0), as.integer(l0), burnin + iter, burnin, 1L, n_sm, n_sm)
sec <- as.numeric(Sys.time() - t0, units = "secs")
# fit$z: matrix (kept iterations x patients) of outer allocations;
# fit$K: number of clusters, fit$G: total number of inner groups,
# fit$logpost: log posterior, all one value per kept iteration.

# ---- 4. Point estimate (minVI) and summary ---------------------------------------
# Use at most 2000 evenly spaced draws: the similarity matrix is n x n per draw.
keep <- unique(round(seq(1, nrow(fit$z), length.out = min(2000, nrow(fit$z)))))
psm <- comp.psm(fit$z[keep, ])          # P(i and j in the same cluster), from the draws
cl <- minVI(psm)$cl                     # point estimate of the partition
ari <- arandi(cl, d$truth)              # its ARI with the true classes
pk <- table(fit$K) / length(fit$K)      # posterior distribution of K
cat(sprintf("%.0f s (%.3f s/iter)\n", sec, sec / (burnin + iter)))
cat("posterior of K:\n"); print(round(pk, 3))
cat(sprintf("estimated K: %d   ARI: %.3f   mean inner groups: %.2f   mean log posterior: %.1f\n",
            length(unique(cl)), ari, mean(fit$G), mean(fit$logpost)))
cat("acceptance (inner split p/a, inner merge p/a, outer split p/a, outer merge p/a):", fit$accept, "\n")
print(table(estimate = cl, truth = d$truth))   # confusion table: estimated clusters x true classes

# ---- 5. Other estimates and diagnostics -----------------------------------------
# other point estimates, and the best partition the chain visited (a diagnostic, not an estimate)
# Binder: point estimate under Binder's loss, chosen among the visited partitions.
cl_b <- minbinder.ext(psm, method = "draws", cls.draw = fit$z[keep, ])$cl
# ARI of every kept draw: apply(matrix, 1, f, ...) runs f on each row.
# If even the best visited partition is far from the truth, no estimator can do better.
ari_draws <- apply(fit$z[keep, ], 1, arandi, d$truth)
cat(sprintf("ARI of: minVI %.3f, Binder %.3f; visited partitions: max %.3f, 95%% quantile %.3f\n",
            ari, arandi(cl_b, d$truth), max(ari_draws), quantile(ari_draws, 0.95)))

# ---- 6. Save ---------------------------------------------------------------------
# saveRDS ~ pickle.dump: the whole list can be read back with readRDS().
tag <- sprintf("%s_%s_seed%d%s", name, init, seed, if (n_sm != 3) paste0("_sm", n_sm) else "")
saveRDS(list(z = fit$z[keep, ], ari_draws = ari_draws, cl_binder = cl_b, K = fit$K, G = fit$G, logpost = fit$logpost, cl = cl, accept = fit$accept,
             z_last = fit$z_last, l_last = fit$l_last, sec = sec, args = args),
        file.path(outdir, paste0("collapsed_", tag, ".rds")))
# One summary row appended to <exp>/output/collapsed.csv (header only if the file is new).
row <- data.frame(data = name, init = init, seed = seed, burnin = burnin, iter = iter, n_sm = n_sm,
                  LambdaS = LambdaS, gammaS = gammaS, K_minVI = length(unique(cl)),
                  K_mode = as.integer(names(which.max(pk))), P_Kmode = round(max(pk), 3),
                  ARI = round(ari, 4), mean_G = round(mean(fit$G), 2),
                  mean_logpost = round(mean(fit$logpost), 1), sec = round(sec))
out <- file.path(outdir, "collapsed.csv")
write.table(row, out, sep = ",", append = file.exists(out), col.names = !file.exists(out), row.names = FALSE)
