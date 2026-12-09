# Reproduction of the experiments in Leone's thesis

This folder reproduces the experiments of Chapter 3 of Leone's master's thesis on the
enriched Hamming mixture model (E-HaMM). Each experiment has its own folder with a README
and a notebook, already rendered from saved results, so you can read them without running anything.

| Folder | Thesis | What it contains |
|---|---|---|
| [`lbp/`](lbp/) | sec. 3.3.1, Table 3.4, Fig. 3.12 | low back pain data. Finding: the reported "ARI 0.91" is the unadjusted Rand index |
| [`simulations/`](simulations/) | sec. 3.2, Tables 3.1-3.3; sec. 3.2.1, Figs. 3.7-3.10 | the simulation studies: Model 1 scenarios, network-based dependence, Models 2-3 |
| `usps/` | sec. 3.3.2 | USPS digits 3, 5, 8 (in progress: very slow, about 1 s per iteration) |

## Shared code

| File | Purpose |
|---|---|
| `src/ehamm_collapsed.cpp` | **collapsed sampler** with split-merge moves: weights, numbers of components, scales and centres are integrated out, only the nested partition is sampled. Model 1 (shared centres) by default; with `tau > 0` Model 2 (inner centres $c_{ms} \sim \text{Hamming}(\zeta_m, \tau)$, summed out exactly) |
| `src/hamming.h` | Hamming-kernel helpers (normalising constants, the $V$ terms of the prior); from the HaMM-SEP-C code of our group |
| `src/ehamm_build.cpp` | compiles the **conditional sampler** of the repository root (thesis Algorithms 3.1-3.2, with the corrections of the `sampler-fixes` branch) |
| `R/datasets.R` | real data sets and their priors (`lbp*`, `usps5*`) |
| `R/generators.R` | simulated data: Model 1 scenarios (`gen_enriched`, same output as Leone's `ham_enr_gen` for the same seed) and network-based dependence (`gen_network`, same output as the HMM paper's code) |
| `R/run_collapsed.R`, `R/run_conditional.R` | one chain on a real data set |
| `R/run_sim.R` | one replicate of a simulation study (data + fit + one csv row) |
| `tests/test_exact.R` | checks the collapsed sampler against the exact posterior on a small data set (every nested partition of 5 observations) for Model 1 (`tau = 0`) and Model 2 (`tau > 0`) |

All scripts are run from this folder, e.g.

    Rscript tests/test_exact.R 30000 0.5      # exact check, Model 2 with tau = 0.5
    Rscript R/run_sim.R model1 2 7            # scenario 2 of Model 1, replicate 7

Requirements: R with `Rcpp`, `mcclust`, `mcclust.ext`, `klaR`, `BDgraph`, `mvtnorm`, `MBCbook`
(`mcclust.ext` is on GitHub: `remotes::install_github("sarawade/mcclust.ext")`).

## Main messages

1. **Rand index versus ARI.** Where we can check it, the "ARI" of the thesis is the unadjusted Rand
   index: Figure 3.12 for LBP, and Table 3.3, whose values (0.33, 0.77-0.78) are the Rand index of a
   single cluster and of two merged classes when the ARI is 0 and 0.57.
2. **HIG convention.** The thesis's $(v, w)$ for the HIG prior on $\sigma$ must be read with $v$ counting
   matches; with the other reading, LBP gives $K = 5$.
3. The data generators reproduce the original scripts exactly, so the simulation results are
   comparable replicate by replicate.

Leone's data files and thesis are not in this repository; `lbp/data/README.md` says where to get the data.
