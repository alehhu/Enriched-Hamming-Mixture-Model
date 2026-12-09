# =============================================================================
# rand.R: the unadjusted Rand index of Figure 3.12, which matches the 0.91 of
# the thesis.
#
# Rand index = share of patient pairs on which two partitions agree (both put
# the pair together, or both apart). The ARI corrects it for chance agreement,
# so it is much lower when one class is large (here 235 of 425 are Nociceptive).
# Result: ARI 0.812, Rand 0.910 (upper bound 0.826 and 0.916, as in ub.R).
#
# Run from reproduction/lbp/figure_check:  Rscript rand.R
# =============================================================================
suppressMessages(library(mcclust))
source("../../R/datasets.R"); truth <- load_ds("lbp", file = "../data/lowbackpain.txt")$truth
e <- read.csv("fig312_reading.csv")       # colours read in Figure 3.12 (see ub.R)
b <- sub("[*]", "", e$fig312)
# Rand index by hand: A[i, j] is TRUE if i and j are in the same group;
# compare the two partitions on every pair i < j (upper triangle).
# It equals arandi(a, b, adjust = FALSE).
ri <- function(a, b) { A <- outer(a, a, "=="); B <- outer(b, b, "=="); u <- upper.tri(A); mean(A[u] == B[u]) }
map <- c("R", "G", "B")
st <- grepl("[*]", e$fig312); b2 <- b; b2[st] <- map[truth[st]]   # upper bound, as in ub.R
cat("Leone fig3.12: ARI", round(arandi(b, truth), 3), " Rand", round(ri(b, truth), 3),
    " | upper bound: ARI", round(arandi(b2, truth), 3), " Rand", round(ri(b2, truth), 3), "\n")
