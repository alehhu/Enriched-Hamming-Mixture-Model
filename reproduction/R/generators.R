# =============================================================================
# generators.R: the simulated data sets of Leone's thesis (sec. 3.2 and 3.2.1).
#
#   gen_enriched()  data from the E-HaMM with shared centres (Model 1, Table 3.1).
#                   Same algorithm and same use of the random numbers as
#                   ham_enr_gen() in data_generation_enriched.R of this repository,
#                   so a given seed gives the same data set.
#   gen_network()   the network-based dependence design of Argiento et al. (sec. 3.2.1):
#                   3 clusters, each generated from a discretised Gaussian graphical
#                   model. Same code as Simulation_network.R and graph_generation.R of
#                   the Hamming mixture model paper.
#   model1_scenario()  the three scenarios of Table 3.1.
# =============================================================================

# ---- Model 1: shared centres, component-specific dispersions ------------------
# K outer clusters; outer cluster k has S[k] inner groups; inner group g has nj[g]
# observations and dispersion sigma[g] (the same on every variable). The centre of
# outer cluster k is category k on every variable (so m must be at least K).
# Hamming kernel: P(y_j = centre) = 1 / (1 + (m - 1) e^{-1/sigma}), and each other
# category has probability e^{-1/sigma} / (1 + (m - 1) e^{-1/sigma}).
gen_enriched <- function(K, S, p, nj, m, sigma, seed) {
  set.seed(seed)
  n <- sum(nj)
  Y <- matrix(0L, n, p)
  outer <- inner <- integer(n)
  row <- 1; g <- 1
  for (k in 1:K) {
    for (s in 1:S[k]) {
      for (i in seq_len(nj[g])) {
        # one observation: each variable drawn independently from the kernel
        Y[row, ] <- sapply(1:p, function(j) {
          prob <- rep(exp(-1 / sigma[g]), m); prob[k] <- 1
          sample(1:m, 1, prob = prob / sum(prob))
        })
        outer[row] <- k; inner[row] <- g; row <- row + 1
      }
      g <- g + 1
    }
  }
  list(Y = Y, outer = outer, inner = inner, m = rep(as.integer(m), p))
}

# The three scenarios of Table 3.1 (all with m = 4 categories, as in the thesis's
# simulation script simulation_code_cf.r; the table does not give m).
#   1: K = 3, two inner groups per cluster of 15 and 50 observations, p = 15,
#      sigma = 0.2, 0.5, 0.7, 0.2, 0.5, 0.7 for the six inner groups;
#   2: K = 4, two inner groups of 50 per cluster, p = 20, sigma = (0.3, 0.5) in each cluster;
#   3: K = 3, inner groups of 15 and 50, p = 50, sigma = 0.4 everywhere.
model1_scenario <- function(scenario) {
  switch(as.character(scenario),
    "1" = list(K = 3, S = c(2, 2, 2), p = 15, nj = rep(c(15, 50), 3), sigma = c(0.2, 0.5, 0.7, 0.2, 0.5, 0.7)),
    "2" = list(K = 4, S = c(2, 2, 2, 2), p = 20, nj = rep(50, 8), sigma = rep(c(0.3, 0.5), 4)),
    "3" = list(K = 3, S = c(2, 2, 2), p = 50, nj = rep(c(15, 50), 3), sigma = rep(0.4, 6)),
    stop("scenario must be 1, 2 or 3"))
}

# ---- Network-based dependence ----------------------------------------------------
# Latent Gaussian data with precision matrix drawn from a G-Wishart on a graph, then
# cut into m categories at the empirical quantiles `propp` (a vector of m + 1
# cumulative probabilities). Copied from gen_UG_data() of graph_generation.R
# (Hamming mixture model code), with graph = TRUE.
gen_UG_data <- function(seed, q, n, M, propp, true_graph) {
  set.seed(seed)
  Precision <- BDgraph::rgwish(n = 1, adj = true_graph, b = 3, D = diag(q), threshold = 1e-8)
  Sigma <- solve(Precision)
  Z <- data.frame(mvtnorm::rmvnorm(n, rep(0, q), Sigma))
  cutoff <- apply(Z, 2, quantile, prob = propp)
  Y <- matrix(NA, nrow(Z), ncol(Z))
  for (j in 1:q) for (k in 2:(M + 1)) Y[(Z[, j] >= cutoff[k - 1, j] & Z[, j] <= cutoff[k, j]), j] <- k - 1
  Y
}

# One data set of the network design (Simulation_network.R): K = 3 clusters of 75
# observations, p = 15 variables, m = 4 categories. In each cluster the graph has
# edge probability q (q = 0 gives independent variables); the clusters differ in
# the category proportions. The graph of cluster k is drawn with set.seed(k), so it
# is the same in every replicate; `seed` changes the Gaussian draws.
gen_network <- function(q, seed, p = 15, nj = 75, m = 4) {
  propp <- matrix(c(0, 0.5, 0.55, 0.75, 1,
                    0, 0.05, 0.1, 0.15, 1,
                    0, 0.05, 0.1, 0.95, 1), m + 1, 3, byrow = FALSE)
  Y <- NULL
  for (k in 1:3) {
    graph <- matrix(0, p, p)
    set.seed(k)
    graph[lower.tri(graph)] <- sample(c(0, 1), p * (p - 1) / 2, replace = TRUE, prob = c(1 - q, q))
    graph <- graph + t(graph)
    Y <- rbind(Y, gen_UG_data(seed = seed, q = p, n = nj, M = m, propp = propp[, k], true_graph = graph))
  }
  storage.mode(Y) <- "integer"
  list(Y = Y, outer = rep(1:3, each = nj), m = rep(as.integer(m), p))
}
