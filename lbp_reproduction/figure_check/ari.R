# =============================================================================
# ari.R: step 5 of the reading of Figure 3.12. ARI of the two read partitions.
#
# est.csv (from samp2.py) has one row per patient: the true class and the colour
# read in Figure 3.11 and in Figure 3.12 (R, G, B). An asterisk marks a dot
# covered by a dot of another colour (an ambiguous reading).
#   Figure 3.11 vs truth: a check of the method (it should be close to 1).
#   Figure 3.12 vs truth: the ARI of Leone's estimated partition.
#
# Run from lbp_reproduction/figure_check:  Rscript ari.R
# =============================================================================
library(mcclust)                          # arandi() = adjusted Rand index
e <- read.csv("est.csv")
a <- sub("[*]", "", e$fig311)             # drop the asterisks ("G*" -> "G")
b <- sub("[*]", "", e$fig312)
cat("fig3.11 vs truth ARI", arandi(a, e$truth), "\n")
cat("fig3.12 (Leone estimate) vs truth ARI", arandi(b, e$truth), "\n")
print(table(e$truth, b))                  # true class x colour in Figure 3.12
