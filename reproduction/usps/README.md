# USPS digits 3, 5, 8 (thesis sec. 3.3.2)

The thesis fits the E-HaMM to the 1,756 USPS images of the digits 3, 5 and 8 (`MBCbook::usps358`),
with every one of the 256 grey-level pixels cut into 5 categories (`cut(X, breaks = 5)` on the whole matrix),
and reports $\hat K = 4$ and "ARI about 0.80". The priors are not stated.

`../R/datasets.R` builds the same data (checked against the encoded matrix used for the thesis):

- `usps5`: HIG $(v, w) = (4.25, 0.25)$ for $m = 5$, the value of Leone's simulation script;
- `usps5_swap`: the two HIG hyperparameters exchanged;
- `usps5v<v>w<w>`: any other pair.

One chain, from `reproduction/`:

    Rscript R/run_collapsed.R usps5 random 1 1000 4000     # name, start, seed, burn-in, iterations

**Status.** On 1,756 x 256 the collapsed sampler needs about 1 s per iteration, so the thesis's
25,000 iterations take about 7 hours per chain. Short runs are in progress; results will be added to `output/`.
