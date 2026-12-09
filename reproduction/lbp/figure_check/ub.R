# =============================================================================
# ub.R: upper bound on the ARI of Figure 3.12.
# Counts every ambiguous (asterisked) reading as correct, i.e. replaces it with
# the colour of the patient's true class, and recomputes the ARI.
# "clean misreads" = patients whose colour in Figure 3.12 is clearly not their
# true class.
#
# Run from reproduction/lbp/figure_check:  Rscript ub.R
# =============================================================================
suppressMessages(library(mcclust))
# fig312_reading.csv: the colour read for each patient in Figure 3.12 (output of samp2.py,
# same patient order as the data); the true classes come from the data file.
source("../../R/datasets.R"); truth <- load_ds("lbp", file = "../data/lowbackpain.txt")$truth
e <- read.csv("fig312_reading.csv")
b <- sub("[*]", "", e$fig312)
map <- c("R", "G", "B")                    # colour of true class 1 (Central), 2 (Nociceptive), 3 (Peripheral)
st <- grepl("[*]", e$fig312)              # TRUE for the ambiguous readings
b2 <- b; b2[st] <- map[truth[st]]         # make them correct
cat("starred:", sum(st), " upper-bound ARI:", arandi(b2, truth), " clean misreads:", sum(b2 != map[truth]), "\n")
