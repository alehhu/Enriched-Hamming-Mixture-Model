# ==============================================================================
# reference_outer.R -- plain-R reference for the outer level of the sampler
#
# A Norm-IFPP mixture of finite mixtures with a flat likelihood, written from
# the full conditionals (Argiento and De Iorio, 2022). It must return
# M - 1 ~ Poisson(mu). It checks the target used by tests/prior_recovery.R.
# Usage: Rscript tests/reference_outer.R
# ==============================================================================
set.seed(1)
n <- 100; mu <- 3; gam <- 0.5; G <- 20000
M <- 4; S <- rep(1, M); Ms <- integer(G)
for (g in 1:G) {
  z   <- sample(M, n, replace = TRUE, prob = S)        # allocations, flat likelihood
  occ <- sort(unique(z)); K <- length(occ)
  nm  <- tabulate(match(z, occ), K)
  u   <- rgamma(1, n, rate = sum(S))                    # all weights, empty ones too
  psi <- (1 + u)^(-gam)
  x   <- 0:200; lp <- log(x + K) - lfactorial(x) + x * log(mu * psi)
  Mna <- sample(x, 1, prob = exp(lp - max(lp)))         # number of empty components
  M   <- K + Mna
  S   <- c(rgamma(K, nm + gam, rate = 1 + u), rgamma(Mna, gam, rate = 1 + u))
  Ms[g] <- M
}
Ms <- Ms[-(1:2000)]
cat(sprintf("reference: mean M %.3f (expected %.3f)\n", mean(Ms), 1 + mu))
print(round(rbind(sampler = tabulate(Ms, 8) / length(Ms), prior = dpois(0:7, mu)), 3))
