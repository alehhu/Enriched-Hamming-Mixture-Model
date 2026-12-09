# =============================================================================
# cmp.R: compares our collapsed-sampler partitions with Leone's (Figure 3.12).
# For each saved LBP chain: number of clusters, ARI with the true classes, and
# ARI with Leone's partition. A high ARI with Leone means we found the same
# partition she shows in the thesis.
#
# Run from reproduction/lbp/figure_check:  Rscript cmp.R
# =============================================================================
suppressMessages(library(mcclust))
source("../../R/datasets.R"); truth <- load_ds("lbp", file = "../data/lowbackpain.txt")$truth
leo <- sub("[*]", "", read.csv("fig312_reading.csv")$fig312)   # Leone's partition
fs <- list.files("../output", "^collapsed_lbp.*rds$", full.names = TRUE)   # all LBP chains
for (f in fs) {
  x <- readRDS(f)                                     # x$cl = minVI partition of that chain
  cat(sprintf("%-45s K=%d ARI(truth)=%.3f ARI(Leone fig)=%.3f\n", basename(f),
              length(unique(x$cl)), arandi(x$cl, truth), arandi(x$cl, leo)))
}
# One chain in detail: Leone's colours x our clusters, and true classes x our clusters.
x <- readRDS("../output/collapsed_lbp_swap_random_seed1.rds")
print(table(leone = leo, ours = x$cl)); print(table(truth = truth, ours = x$cl))
