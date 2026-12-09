# =============================================================================
# mca.R: step 1 of the reading of Figure 3.12 of Leone's thesis.
#
# Figures 3.11 (true classes) and 3.12 (Leone's estimated partition) plot the
# 425 LBP patients on the first two dimensions of a Multiple Correspondence
# Analysis (MCA). We recompute the same MCA, so we know where each patient
# sits in the plots. Next steps: blobs.py, fit2.R, samp2.py.
#
# Run from reproduction/lbp/figure_check:  Rscript mca.R
# Output: mca.csv with columns d1, d2 (MCA coordinates) and g (true class).
# =============================================================================
library(FactoMineR)      # provides MCA()

lbp <- read.table("../data/lowbackpain.txt", header = TRUE)
lbp <- lbp[complete.cases(lbp), ]            # the 425 patients without missing answers
X <- lbp[, -ncol(lbp)]                        # the 36 answers (drop the diagnosis column)
X[] <- lapply(X, factor)                      # MCA needs categorical columns (factors)
m <- MCA(X, ncp = 2, graph = FALSE)           # keep 2 dimensions, do not plot
co <- m$ind$coord                             # 425 x 2 matrix of patient coordinates
# The ranges match the axes of the figures (about -0.56..1.44 and -0.43..0.95).
cat(range(co[, 1]), range(co[, 2]), "\n")
write.csv(data.frame(d1 = co[, 1], d2 = co[, 2], g = lbp$group), "mca.csv", row.names = FALSE)
