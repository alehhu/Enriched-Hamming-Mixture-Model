# =============================================================================
# datasets.R: the real data sets of Leone's thesis and their priors, in one function.
#
# load_ds(name) returns a list (like a Python dict) with:
#   Y       n x p integer matrix, Y[i, j] = category of observation i on variable j (1..m_j)
#   m       number of levels of each variable (a vector of length p)
#   truth   the true classes, used only to compute the ARI
#   v, w    the HIG prior on the dispersions, one value per variable
#           (v counts matches, w mismatches; the thesis calls them u and v)
#   LambdaM, gammaM  Poisson mean and Dirichlet parameter of the outer level
#
# Names:
#   lbp          low back pain (sec. 3.3.1): the 425 complete patients, 36 binary
#                criteria; HIG (v, w) = (3, 0.5) as in the thesis;
#   lbp_swap     the two HIG hyperparameters exchanged, (v, w) = (0.5, 3);
#   lbpv<v>w<w>  any HIG prior, e.g. lbpv0.25w6 means v = 0.25, w = 6;
#   usps5        USPS digits 3, 5, 8 (sec. 3.3.2): 1756 images, all 256 pixels cut
#                into 5 equal-width classes. The thesis does not give the priors: we
#                use those of its simulations for m = 5, (v, w) = (4.25, 0.25) (sec. 3.2);
#   usps5_swap, usps5v<v>w<w>   as for lbp.
# Outer level: Lambda_M = 5, gamma_M = 0.2247071 for all of them (the LBP values).
#
# Data: the LBP file is NOT in the repository (see lbp/data/README.md); USPS comes
# from the R package MBCbook. Run everything from the reproduction/ folder.
#
# Usage inside R:  source("R/datasets.R"); d <- load_ds("lbp"); d$Y
# =============================================================================

# Reads the two numbers of a name like "lbpv0.25w6" -> c(0.25, 6).
parse_vw <- function(name, prefix) {
  as.numeric(regmatches(name, regexec(paste0("^", prefix, "v([0-9.]+)w([0-9.]+)$"), name))[[1]][2:3])
}

load_ds <- function(name, file = "lbp/data/lowbackpain.txt") {
  if (name %in% c("lbp", "lbp_swap") || grepl("^lbpv", name)) {
    if (!file.exists(file)) stop("data file not found: put lowbackpain.txt in reproduction/lbp/data/")
    lbp <- read.table(file, header = TRUE)
    lbp <- lbp[complete.cases(lbp), ]          # drop the 39 patients with missing answers -> 425
    # factor() turns the 3 diagnosis names into categories; as.integer gives 1, 2, 3
    # (alphabetical: Central, Nociceptive, Peripheral).
    truth <- as.integer(factor(lbp$group))
    Y <- unname(as.matrix(lbp[, -ncol(lbp)]))
    hv <- c(3, 0.5)                              # (v, w)
    if (name == "lbp_swap") hv <- c(0.5, 3)
    if (grepl("^lbpv", name)) hv <- parse_vw(name, "lbp")
    m <- as.integer(apply(Y, 2, function(x) length(unique(x))))   # 2 for every criterion
  } else if (name %in% c("usps5", "usps5_swap") || grepl("^usps5v", name)) {
    data("usps358", package = "MBCbook", envir = environment())  # 1756 images of 3, 5, 8
    X <- as.matrix(usps358[, -1])                # 256 pixel intensities in [0, 2]
    truth <- as.integer(factor(usps358[, 1]))    # 1 = digit 3, 2 = digit 5, 3 = digit 8
    # 5 equal-width classes over the whole range of the intensities
    Y <- matrix(as.integer(cut(X, breaks = 5)), nrow(X))
    hv <- c(4.25, 0.25)
    if (name == "usps5_swap") hv <- c(0.25, 4.25)
    if (grepl("^usps5v", name)) hv <- parse_vw(name, "usps5")
    m <- rep(5L, ncol(Y))                        # all 5 classes possible, even if a pixel uses fewer
  } else stop("unknown data set")                # stop() raises an error
  storage.mode(Y) <- "integer"
  v <- rep(hv[1], ncol(Y)); w <- rep(hv[2], ncol(Y))   # same prior on every variable
  # The last expression of a function is its return value.
  list(Y = Y, m = m, truth = truth, v = v, w = w, LambdaM = 5, gammaM = 0.2247071)
}
