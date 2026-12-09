# =============================================================================
# run_conditional.R: one chain of the CONDITIONAL E-HaMM sampler (Algorithms
# 3.1-3.2 of Leone's thesis, with the corrections of the sampler-fixes branch)
# on the LBP data, then the point estimate, its ARI and its Rand index.
#
# The sampler is the C++ code in the root folder of this repository; it is
# compiled through src/ehamm_build.cpp.
# Prior: Lambda = 5, gamma = 0.2247071 (outer level), nu = 3, sig_s = 0.2247071
#   (inner level), HIG (v, w) = (3, 0.5): the settings of the thesis.
#   v is the shape that counts matches, w the one that counts mismatches;
#   the thesis calls them u and v.
# Start: random, as in Leone's simulation_code_cf.r (8 outer x 4 inner).
# Point estimate: minVI on the outer allocations; ARI with mcclust::arandi
#   (adjusted), and the unadjusted Rand index with arandi(..., adjust = FALSE).
#
# Usage (from reproduction/, in a terminal):
#   [EHAMM_SWAP=1] Rscript R/run_conditional.R <seed> [burnin] [iter after burn-in]
#   EHAMM_SWAP=1 swaps the two HIG hyperparameters (sampler label gets "_swap").
#   Example: EHAMM_SWAP=1 Rscript R/run_conditional.R 1
# One row per run is appended to lbp/output/conditional.csv.
#
# R reminders for Python users:
#   x <- 3          assignment (like x = 3)
#   c(1, 2, 3)      a vector; R indexes from 1, and x[-1] DROPS the first element
#   d$Y             the field "Y" of the list (or data frame) d, like d["Y"]
#   if (...) a else b   is an expression and returns a value, like a ternary
#   most functions are vectorised: m <= 5 compares every element of m at once
# =============================================================================

# ---- 1. Command-line arguments ------------------------------------------------
# commandArgs(trailingOnly = TRUE) is R's sys.argv[1:]: a character vector.
args    <- commandArgs(trailingOnly = TRUE)
seed    <- as.integer(args[1])
# Optional arguments with defaults: 5000 burn-in iterations, then 20000 kept.
burnin  <- if (length(args) >= 2) as.integer(args[2]) else 5000
totiter <- if (length(args) >= 3) as.integer(args[3]) else 20000

# ---- 2. Compile the C++ sampler and load packages ------------------------------
# The include path points to the repository root, where sampler.cpp & co. live.
# sourceCpp defines the R function ehamm_mcmc() used below.
Sys.setenv(PKG_CPPFLAGS = paste0("-I", normalizePath("..")))
suppressMessages(Rcpp::sourceCpp("src/ehamm_build.cpp", rebuild = TRUE))
# mcclust: comp.psm (posterior similarity matrix) and arandi (ARI).
# mcclust.ext: minVI, the point estimate under the "variation of information" loss.
suppressMessages({library(mcclust); library(mcclust.ext)})

# ---- 3. Data and prior ---------------------------------------------------------
source("R/datasets.R")
d <- load_ds("lbp")                     # 425 x 36 answers, truth, HIG (3, 0.5)
Y <- d$Y; m <- d$m; n <- nrow(Y); p <- ncol(Y)
hv <- d$v; hw <- d$w                    # HIG hyperparameters, one value per variable
# Sensitivity check: exchange the two hyperparameters (v, w) -> (w, v).
# Sys.getenv reads an environment variable, like os.environ.get.
if (Sys.getenv("EHAMM_SWAP") == "1") { tmp <- hv; hv <- hw; hw <- tmp }
# Lambda, gam: Poisson mean and Dirichlet parameter of the OUTER level (clusters);
# nu, sig_s: the same for the INNER level (groups inside each cluster).
Lambda <- 5; gam <- 0.2247071; nu <- 3; sig_s <- 0.2247071

# ---- 4. Random starting point -------------------------------------------------
set.seed(seed)                       # seed of R's random generator, for reproducibility
M0 <- 8; S0 <- rep(4, M0)            # 8 outer components, each with 4 inner ones
# Outer allocation of each patient: a random number in 0..7 (the C++ code counts from 0).
m0 <- sample(M0, n, replace = TRUE) - 1
# Inner allocation: a random number in 0..3, inside the patient's outer component.
# sapply(v, f) applies f to each element of v and returns a vector (a list comprehension).
s0 <- sapply(m0, function(k) sample(S0[k + 1], 1) - 1)

# ---- 5. Run the MCMC chain ------------------------------------------------------
# Starting values: equal unnormalised weights, all centres at category 1,
# all dispersions sigma at 0.5. attrsize = number of levels of each variable.
t0 <- Sys.time()
fit <- suppressMessages(ehamm_mcmc(Y = Y, m_init = m0, s_init = s0,
         w_un_init = rep(1, M0), q_un_init = rep(1, sum(S0)),
         center_init = matrix(1, p, M0), sigma_init = matrix(0.5, p, sum(S0)),
         M_init = M0, S_init = S0, attrsize = m, v_init = hv, w_init = hw,
         burnin = burnin, totiter = totiter, mu = Lambda, nu = nu,
         sig_m = gam, sig_s = sig_s))
sec <- as.numeric(Sys.time() - t0, units = "secs")
# fit$m: matrix (iterations x patients) of outer allocations after burn-in;
# fit$k: number of occupied clusters K at each iteration.

# ---- 6. Point estimate and accuracy -------------------------------------------
# comp.psm: posterior similarity matrix, P(patient i and j in the same cluster).
# minVI: the partition that minimises the expected variation of information.
cl <- minVI(comp.psm(fit$m))$cl
# Posterior mode of K: table() counts each value, which.max picks the most frequent.
mode_k <- as.integer(names(which.max(table(fit$k))))
# One row with the results. arandi(a, b) is the ARI; adjust = FALSE gives the plain
# Rand index (the share of patient pairs on which the two partitions agree).
row <- data.frame(dataset = "lbp", sampler = paste0("corrected", if (Sys.getenv("EHAMM_SWAP") == "1") "_swap" else ""),
                  seed = seed, burnin = burnin, iter = totiter, K_minVI = length(unique(cl)), K_mode = mode_k,
                  ARI = round(arandi(cl, d$truth), 4), Rand = round(arandi(cl, d$truth, adjust = FALSE), 4),
                  sec = round(sec))

# ---- 7. Save -------------------------------------------------------------------
# Append the row to the csv; write the header only if the file does not exist yet.
out <- file.path("lbp", "output", "conditional.csv")
write.table(row, out, sep = ",", append = file.exists(out), col.names = !file.exists(out), row.names = FALSE)
print(row)
