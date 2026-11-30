# ==============================================================================
# prior_recovery.R -- prior-recovery test of the E-HaMM sampler
#
# The sampler is compiled with -DEHAMM_NO_LIKELIHOOD, which sets the Hamming
# kernel to 1. The posterior then equals the prior, so a correct sampler must
# return M - 1 ~ Poisson(mu) and S_m - 1 ~ Poisson(nu) for every allocated
# outer component m. The script prints, for M and for S_m, the sampled
# frequencies next to the Poisson probabilities, the means and the total
# variation distance.
#
# Usage (from any folder):
#   Rscript tests/prior_recovery.R [mu] [nu] [sig_m] [sig_s] [iterations]
# ==============================================================================
args  <- commandArgs(trailingOnly = TRUE)
mu    <- if (length(args) >= 1) as.numeric(args[1]) else 3
nu    <- if (length(args) >= 2) as.numeric(args[2]) else 2
sig_m <- if (length(args) >= 3) as.numeric(args[3]) else 0.5
sig_s <- if (length(args) >= 4) as.numeric(args[4]) else 0.5
iter  <- if (length(args) >= 5) as.integer(args[5]) else 20000

here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
root <- dirname(here)
Sys.setenv(PKG_CPPFLAGS = "-DEHAMM_NO_LIKELIHOOD")
suppressMessages(Rcpp::sourceCpp(file.path(root, "enriched_hamming_centerfixed_class.cpp"), rebuild = TRUE))
Sys.unsetenv("PKG_CPPFLAGS")

set.seed(1)
n <- 100; p <- 3
Y <- matrix(sample(1:3, n * p, replace = TRUE), n, p)   # not used: flat likelihood
M0 <- 4; S0 <- rep(2, M0)
m0 <- sample(M0, n, replace = TRUE) - 1
s0 <- sapply(m0, function(k) sample(S0[k + 1], 1) - 1)
fit <- suppressMessages(run_mcmc_cpp(Y = Y, m_init = m0, s_init = s0,
        w_un_init = rep(1, M0), q_un_init = rep(1, sum(S0)),
        center_init = matrix(1, p, M0), sigma_init = matrix(0.5, p, sum(S0)),
        M_init = M0, S_init = S0, attrsize = rep(3L, p),
        v_init = rep(3, p), w_init = rep(0.5, p), burnin = 2000, totiter = iter,
        mu = mu, nu = nu, sig_m = sig_m, sig_s = sig_s))

# S of the allocated outer components: the first K entries after relabelling
S_alloc <- unlist(mapply(function(S, k) S[seq_len(k)], fit$S, fit$k))
compare <- function(x, lambda, name) {
  kk  <- 1:max(8, max(x))
  emp <- tabulate(x, nbins = max(kk))[kk] / length(x)
  th  <- dpois(kk - 1, lambda)
  tv  <- 0.5 * sum(abs(emp - th)) + 0.5 * (1 - sum(th))
  cat(sprintf("\n%s: mean %.3f (expected %.3f); total variation distance %.3f\n",
              name, mean(x), 1 + lambda, tv))
  print(round(rbind(sampler = emp, prior = th), 3)[, 1:8])
}
cat(sprintf("mu = %g, nu = %g, sig_m = %g, sig_s = %g, %d iterations after 2000 burn-in\n",
            mu, nu, sig_m, sig_s, iter))
compare(fit$M, mu, "M (outer components)")
compare(S_alloc, nu, "S_m of allocated outer components")
cat(sprintf("\nK (allocated outer components): mean %.3f\n", mean(fit$k)))
