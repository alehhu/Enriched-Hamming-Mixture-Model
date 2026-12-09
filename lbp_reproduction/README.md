# Low back pain: reproducing the result of Leone's thesis

Leone's thesis (Section 3.3.1, Table 3.4) reports that the E-HaMM with shared centres finds
$\hat K = 3$ clusters on the low back pain (LBP) data, with "ARI 0.91" against the expert diagnosis.
This folder reproduces that analysis with two samplers and explains the number.

**Main findings**

- **The 0.91 is the unadjusted Rand index, not the ARI.** We read the partition shown in
  Figure 3.12 of the thesis point by point (`figure_check/`). Against the diagnosis it has
  ARI 0.812 (at most 0.826) and unadjusted Rand index 0.910.
- **We reproduce that partition.** With the two HIG hyperparameters exchanged, both samplers give
  $\hat K = 3$ from every start, with ARI 0.82-0.83 and Rand 0.91-0.92. Our partitions have
  ARI 0.90-0.94 with Leone's.
- **An ARI of 0.91 cannot be reached.** Over a grid of 8 HIG priors, no partition visited by any
  chain has an ARI above 0.86.
- **The HIG convention matters.** With the prior as written in the thesis, $(v, w) = (3, 0.5)$, the
  dominant posterior mode is $K = 5$ (ARI about 0.53): the Peripheral class is split in two.

The full write-up, with all tables and plots, is in the notebooks:
[`LBP_reproduction.html`](LBP_reproduction.html) (English) and
[`LBP_riproduzione.html`](LBP_riproduzione.html) (Italian). They are already rendered
from the saved results, so you can read them without running anything (download the file and open
it in a browser, or render the `.Rmd` in RStudio).

## Settings

As in the thesis (Section 3.3.1): 425 patients with complete answers, 36 binary criteria;
25,000 iterations with 5,000 burn-in; $\Lambda_M = 5$, $\Lambda_S = 3$,
$\gamma_M = \gamma_S = 0.2247$; HIG prior $(v, w) = (3, 0.5)$; point estimate by minVI.

Notation: $v$ counts matches and $w$ mismatches in the HIG prior; the thesis calls them $u$ and $v$.

## Contents

| path | what |
|---|---|
| `R/datasets.R` | loads the data and the priors (`lbp`, `lbp_swap`, `lbpv<v>w<w>`) |
| `R/run_conditional.R` | conditional sampler (thesis Algorithms 3.1-3.2, the corrected code in the repository root) |
| `R/run_collapsed.R` | collapsed sampler with split-merge moves |
| `src/ehamm_collapsed.cpp`, `src/hamming.h` | the collapsed sampler (`hamming.h` comes from the HaMM-SEP-C code of the group) |
| `src/ehamm_build.cpp` | compiles the conditional sampler of the repository root |
| `tests/test_exact.R` | checks the collapsed sampler against the exact posterior on a small data set |
| `figure_check/` | reading of Figure 3.12 of the thesis (see its README) |
| `output/` | all results: `collapsed.csv` and `conditional.csv` (one row per chain), `.rds` files and logs |
| `LBP_reproduction.Rmd`, `LBP_riproduzione.Rmd` | the notebooks, which read only `output/` |
| `data/` | put the data file here (not included, see `data/README.md`) |

## How to run

The data are not in the repository: put `lowbackpain.txt` in `data/`. Then, from this folder:

    Rscript R/run_collapsed.R lbp_swap random 1 5000 20000     # one collapsed chain, about 8 minutes
    EHAMM_SWAP=1 Rscript R/run_conditional.R 1                 # one conditional chain, about 20 minutes
    Rscript tests/test_exact.R                                 # exact check of the collapsed sampler

Each run appends one row to `output/collapsed.csv` or `output/conditional.csv`.
R packages: Rcpp, RcppGSL (and the GSL library), mcclust, mcclust.ext, FactoMineR, rmarkdown.
