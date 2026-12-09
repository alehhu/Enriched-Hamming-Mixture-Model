# Simulation studies of the thesis

Reproduction of the simulation studies of Leone's thesis with the collapsed E-HaMM sampler
(`../src/ehamm_collapsed.cpp`). The results are summarised in the notebook
[`simulations.html`](simulations.html), rendered from the saved csv files (`simulations.Rmd` to re-render it in RStudio).

| Design | Thesis | Settings | Methods |
|---|---|---|---|
| `model1` | sec. 3.2, Tables 3.1-3.2 | scenarios 1-3 (Table 3.1), 20 replicates each | E-HaMM (Model 1) |
| `network` | sec. 3.2.1, Figs. 3.7-3.10 | 3 clusters of 75, $p = 15$, edge probability $q \in \{0, 0.15, 0.3, 0.5\}$ | E-HaMM, HMM, K-modes with the true $K$ |
| `model23` | sec. 3.2, Table 3.3 | 3 clusters of 2 x 50, $p = 15$, $\sigma \in \{0.3, 0.4, 0.5\}$, 20 replicates | Model 2 with $\tau = 0.05$ and $\tau = 1$; Model 3 with small $\tau$ |

All fits: 20,000 iterations with 5,000 burn-in, $\Lambda_M = 5$, $\Lambda_S = 3$, $\gamma = 0.2$,
HIG $(v, w) = (4.5, 0.25)$ for $m = 4$ categories, random start, minVI point estimate.
For every replicate we save both the ARI and the unadjusted Rand index.

## How the models are fitted

- **HMM** = the same sampler with $\Lambda_S \approx 0$: every cluster has a single inner group.
- **Model 2** puts $c_{ms} \sim \text{Hamming}(\zeta_m, \tau)$ on the inner centres. Given the partition,
  the inner centres are independent given $\zeta_m$, so they can be summed out exactly: for every value of
  $\zeta_{mj}$ the inner group contributes $\log \sum_h P(c = h \mid \zeta)\, R(h)$ instead of $\log R(\zeta)$.
  `../tests/test_exact.R` checks this against enumeration (`Rscript tests/test_exact.R 30000 0.5`).
- **Model 3** (scales shared by the inner groups of a cluster) does not collapse in the same way. For
  the small $\tau$ of Table 3.3 ($e^{-1/\tau} < 2 \cdot 10^{-9}$) every inner centre equals $\zeta_m$, the inner
  groups of a cluster share centre and scales, and the outer posterior is the HMM's: that is what we run (`m3small`).
  We do not reproduce Model 3 with $\tau = 1$.

## Files

| File | Content |
|---|---|
| `output/<design>.csv` | one row per replicate and method: $\hat K$ (minVI), mode of the posterior of $K$ and its probability, ARI, Rand, mean number of inner groups, run time |
| `output/runs/*.rds` | estimated partition, trace of $K$ and true partition of each replicate |
| `logs/` | the console output of each run |

One replicate, from `reproduction/`:

    Rscript R/run_sim.R model1 2 7             # design, scenario, replicate (= seed), method
    Rscript R/run_sim.R network 0.3 1 hmm
    Rscript R/run_sim.R model23 0.4 1 m2t0.05

A replicate takes 4-10 minutes; the whole study was run 8 replicates at a time.
