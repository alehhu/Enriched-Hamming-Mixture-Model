# =============================================================================
# datasets.R: the low back pain (LBP) data and the priors, in one function.
#
# load_ds(name) returns a list (like a Python dict) with:
#   Y       n x p integer matrix, Y[i, j] = answer of patient i to criterion j (1 or 2)
#   m       number of levels of each variable (a vector of length p, all 2 here)
#   truth   the expert diagnosis (1 = Central, 2 = Nociceptive, 3 = Peripheral),
#           used only to compute the ARI
#   v, w    the HIG prior on the dispersions, one value per variable
#           (v counts matches, w mismatches; the thesis calls them u and v)
#   LambdaM, gammaM  Poisson mean and Dirichlet parameter of the outer level
#
# Names:
#   lbp: the 425 complete patients, settings of Leone's thesis (sec. 3.3.1): (v, w) = (3, 0.5);
#   lbp_swap: the two HIG hyperparameters exchanged, (v, w) = (0.5, 3);
#   lbpv<v>w<w>: any HIG prior, e.g. lbpv0.25w6 means v = 0.25, w = 6
#     (used for the grid over the prior).
#
# The data file is NOT in the repository: put lowbackpain.txt (464 patients,
# 36 criteria coded 1/2, diagnosis in the last column "group") in
# lbp_reproduction/data/. Run everything from lbp_reproduction/.
#
# Usage inside R:  source("R/datasets.R"); d <- load_ds("lbp"); d$Y
# =============================================================================
load_ds <- function(name, file = "data/lowbackpain.txt") {
  if (!(name %in% c("lbp", "lbp_swap") || grepl("^lbpv", name))) stop("unknown data set")
  if (!file.exists(file)) stop("data file not found: put lowbackpain.txt in lbp_reproduction/data/")
  lbp <- read.table(file, header = TRUE)
  lbp <- lbp[complete.cases(lbp), ]          # drop the 39 patients with missing answers -> 425
  # factor() turns the 3 diagnosis names into categories; as.integer gives 1, 2, 3
  # (alphabetical: Central, Nociceptive, Peripheral).
  truth <- as.integer(factor(lbp$group))
  Y <- unname(as.matrix(lbp[, -ncol(lbp)])); storage.mode(Y) <- "integer"
  hv <- c(3, 0.5); if (name == "lbp_swap") hv <- c(0.5, 3)     # (v, w)
  # For "lbpv<v>w<w>" read the two numbers from the name with a regular expression.
  if (grepl("^lbpv", name)) hv <- as.numeric(regmatches(name, regexec("^lbpv([0-9.]+)w([0-9.]+)$", name))[[1]][2:3])
  v <- rep(hv[1], ncol(Y)); w <- rep(hv[2], ncol(Y))           # same prior on all 36 variables
  # Number of levels: the distinct values of each column (apply over columns = margin 2).
  m <- as.integer(apply(Y, 2, function(x) length(unique(x))))
  # The last expression of a function is its return value.
  list(Y = Y, m = m, truth = truth, v = v, w = w, LambdaM = 5, gammaM = 0.2247071)
}
