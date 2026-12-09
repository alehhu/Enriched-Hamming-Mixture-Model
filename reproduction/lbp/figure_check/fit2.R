# =============================================================================
# fit2.R: step 3 of the reading of Figure 3.12. Finds the map from MCA
# coordinates to pixel positions in the two figure images.
#
# Input: mca.csv (from mca.R) and img-*.png.blobs.csv (from blobs.py: one row
# per coloured dot found in the image, with its colour, centre x, y and size n).
# Model: pixel_x = a + b*d1 + c*d2, pixel_y = a' + b'*d1 + c'*d2 (an affine map).
# Start from a rough map read off the grid lines, then repeat 5 times:
#   1. place every patient in the image with the current map;
#   2. match each single dot (not two overlapping dots) to the nearest patient;
#   3. refit the map by least squares (lm) on the matches closer than 30 px.
# On Figure 3.11 a dot is matched only to a patient of the same true class,
# since there the colour is the true class.
# Result: median error 4-5 px, while a dot has a radius of about 11 px.
#
# Run from reproduction/lbp/figure_check:  Rscript fit2.R
# Output: cal.rds with the two maps (the coefficients are copied into samp2.py).
# =============================================================================
d <- read.csv("mca.csv")
# Colour of each patient in Figure 3.11 (ggplot's default red, green, blue).
col <- c("Central Neuropathic" = "R", "Nociceptive" = "G", "Peripheral Neuropathic" = "B")[d$g]

fitimg <- function(f, cx, cy, usecol) {
  b <- read.csv(f)
  b <- b[b$x < 0.78 * max(b$x) | b$x < 1700, ]   # drop the dots of the legend (right edge)
  s <- b[b$n < 1.3 * median(b$n), ]               # keep single dots, not merged ones
  X <- cbind(1, d$d1, d$d2)                       # design matrix: intercept, d1, d2
  for (it in 1:5) {
    px <- X %*% cx; py <- X %*% cy                # %*% is matrix product
    # For each dot, the index of the nearest patient (of the same colour if usecol).
    nn <- sapply(seq_len(nrow(s)), function(i) {
      dd <- (px - s$x[i])^2 + (py - s$y[i])^2
      if (usecol) dd[col != s$col[i]] <- Inf
      which.min(dd)
    })
    dist <- sqrt((px[nn] - s$x)^2 + (py[nn] - s$y)^2); ok <- dist < 30
    # lm(y ~ x1 + x2) is linear regression; coef() returns intercept and slopes.
    cx <- coef(lm(s$x[ok] ~ d$d1[nn[ok]] + d$d2[nn[ok]]))
    cy <- coef(lm(s$y[ok] ~ d$d1[nn[ok]] + d$d2[nn[ok]]))
    cat(f, it, sum(ok), median(dist), round(cx, 2), round(cy, 2), "\n")   # iteration, matches, median error, map
  }
  list(cx = cx, cy = cy)
}
# Starting maps from the grid lines: x = 0 and y = 0 at these pixels, and pixels per unit.
f1 <- fitimg("img-000.png.blobs.csv", c(635, 733, 0), c(1019.5, 0, -977), TRUE)       # Figure 3.11
f2 <- fitimg("img-005.png.blobs.csv", c(759, 892.6, 0), c(1118.5, 0, -977.5), FALSE)  # Figure 3.12
saveRDS(list(f1, f2), "cal.rds")
