# Exact check of the collapsed E-HaMM sampler (ehamm_collapsed.cpp).
#
# On a data set small enough to enumerate every nested partition (outer
# clusters, inner groups inside each), the joint log p(Y, z, l) is computed in
# plain R, independently of the C++ code (numerical integration for I, direct
# sum for V). The script checks that
#   1. the C++ log joint equals the R one on every nested partition;
#   2. the chain's visit frequencies match the exact posterior of the outer
#      partition, of K (outer clusters) and of the total number of inner groups;
#   3. with a flat likelihood, the same holds for the prior.
# With tau > 0 the same checks are made for Model 2 (hierarchical centres: inner centres
# c_ms ~ Hamming(zeta_m, tau), summed out); tau = 0 is Model 1 (shared centres).
# Usage (from reproduction/): Rscript tests/test_exact.R [iterations] [tau]
args <- commandArgs(trailingOnly = TRUE)
iter <- if (length(args) >= 1) as.integer(args[1]) else 100000
tau  <- if (length(args) >= 2) as.numeric(args[2]) else 0
here <- "src"   # run from reproduction/
Rcpp::sourceCpp(file.path(here, "ehamm_collapsed.cpp"))

set.seed(3)
n <- 5; m <- c(2L, 3L, 2L); p <- length(m)
Y <- cbind(c(1, 1, 2, 2, 1), c(1, 2, 3, 3, 1), c(2, 2, 1, 1, 2)); storage.mode(Y) <- "integer"
v <- c(2, 1.5, 2); w <- c(0.5, 0.25, 0.5)
LM <- 1.5; gM <- 0.7; LS <- 1; gS <- 0.5

# ---- independent R implementation of the collapsed joint ----
I <- function(mm, a, b) integrate(function(t) t^b * (1 + (mm - 1) * t)^(-(a + b)), 0, 1, rel.tol = 1e-12)$value
logV <- function(N, k, g, L) {
  if (N == 0 && k == 0) return(0)
  M <- k:(k + 400)
  lt <- lgamma(M + 1) - lgamma(M - k + 1) + lgamma(g * M) - lgamma(g * M + N) + dpois(M - 1, L, log = TRUE)
  mx <- max(lt); mx + log(sum(exp(lt - mx)))
}
logR <- function(j, a, s) log(I(m[j], v[j] + a, w[j] + s - a)) - log(I(m[j], v[j], w[j]))
logjoint_R <- function(z, l, flat = FALSE) {
  out <- logV(n, length(unique(z)), gM, LM)
  for (o in unique(z)) {
    io <- which(z == o); N <- length(io); groups <- unique(l[io])
    out <- out + lgamma(gM + N) - lgamma(gM) + logV(N, length(groups), gS, LS)
    for (g in groups) out <- out + lgamma(gS + sum(l[io] == g)) - lgamma(gS)
    if (!flat) for (j in 1:p) {
      # lr[g, h] = log R of inner group g if its centre were h
      lr <- t(sapply(groups, function(g) { ig <- io[l[io] == g]
        sapply(1:m[j], function(h) logR(j, sum(Y[ig, j] == h), length(ig))) }))
      if (length(groups) == 1) lr <- matrix(lr, nrow = 1)
      if (tau > 0) {   # Model 2: sum each inner centre out under Hamming(zeta, tau)
        k <- outer(1:m[j], 1:m[j], function(h, z) ifelse(h == z, 1, exp(-1 / tau)))
        k <- k / (1 + (m[j] - 1) * exp(-1 / tau))      # k[h, zeta] = P(c = h | zeta)
        terms <- sapply(1:m[j], function(z) sum(log(exp(lr) %*% k[, z])))
      } else terms <- colSums(lr)                      # Model 1: every inner centre = zeta
      out <- out + log(mean(exp(terms)))
    }
  }
  out
}

# ---- enumerate nested partitions ----
setparts <- function(k) {            # restricted growth strings of length k
  if (k == 1) return(list(1L))
  prev <- setparts(k - 1); out <- list()
  for (s in prev) for (b in 1:(max(s) + 1)) out[[length(out) + 1]] <- c(s, b)
  out
}
outer_parts <- setparts(n)
states <- list()
for (z in outer_parts) {
  blocks <- split(seq_len(n), z)
  inner_choices <- lapply(blocks, function(b) setparts(length(b)))
  grid <- expand.grid(lapply(inner_choices, seq_along))
  for (r in seq_len(nrow(grid))) {
    l <- integer(n)
    for (b in seq_along(blocks)) l[blocks[[b]]] <- inner_choices[[b]][[grid[r, b]]]
    states[[length(states) + 1]] <- list(z = z, l = l)
  }
}
cat("nested partitions enumerated:", length(states), "\n")
Z <- do.call(rbind, lapply(states, `[[`, "z")); L <- do.call(rbind, lapply(states, `[[`, "l"))
storage.mode(Z) <- storage.mode(L) <- "integer"

lj_R <- sapply(states, function(s) logjoint_R(s$z, s$l))
lj_C <- ehamm_log_joint(Y, m, v, w, LM, gM, LS, gS, Z, L, tau)
cat(sprintf("1. max |log joint C++ - R| over all nested partitions: %.2e\n", max(abs(lj_R - lj_C))))

key_outer <- apply(Z, 1, paste, collapse = "")
summ <- function(lj, label, flat = FALSE) {
  pr <- exp(lj - max(lj)); pr <- pr / sum(pr)
  exact_part <- tapply(pr, key_outer, sum)
  exact_K <- tapply(pr, apply(Z, 1, max), sum)
  exact_G <- tapply(pr, sapply(seq_len(nrow(Z)), function(r) nrow(unique(cbind(Z[r, ], L[r, ])))), sum)
  set.seed(1)
  fit <- ehamm_collapsed(Y, m, v, w, LM, gM, LS, gS, rep(1L, n), rep(1L, n), iter + 2000, 2000,
                         flat_likelihood = flat, tau = tau)
  chain_part <- table(factor(apply(fit$z, 1, paste, collapse = ""), levels = names(exact_part))) / nrow(fit$z)
  chain_K <- table(factor(fit$K, levels = names(exact_K))) / length(fit$K)
  chain_G <- table(factor(fit$G, levels = names(exact_G))) / length(fit$G)
  tv <- function(a, b) 0.5 * sum(abs(as.numeric(a) - as.numeric(b)))
  cat(sprintf("%s: TV outer partition %.4f (52 partitions), TV K %.4f, TV total inner groups %.4f\n",
              label, tv(chain_part, exact_part), tv(chain_K, exact_K), tv(chain_G, exact_G)))
  print(round(rbind(exact_K = as.numeric(exact_K), chain_K = as.numeric(chain_K)), 4))
  print(round(rbind(exact_G = as.numeric(exact_G), chain_G = as.numeric(chain_G)), 4))
  cat("acceptance (inner split p/a, inner merge p/a, outer split p/a, outer merge p/a):", fit$accept, "\n")
}
summ(lj_C, "2. posterior")
lj_flat <- sapply(states, function(s) logjoint_R(s$z, s$l, flat = TRUE))
summ(lj_flat, "3. prior (flat likelihood)", flat = TRUE)
