# Enriched Hamming Mixture Model

## Fork notes (Bayesian Statistics project R3, Politecnico di Milano)

This fork of [benedettasleone/Enriched-Hamming-Mixture-Model](https://github.com/benedettasleone/Enriched-Hamming-Mixture-Model) adds:

- `hyperg.hpp`, which the sampler includes but which was missing, so the code now compiles with
  `Rcpp::sourceCpp("enriched_hamming_centerfixed_class.cpp")` (needs GSL and the R packages Rcpp and RcppGSL);
- `tests/prior_recovery.R`, a prior-recovery test: with the likelihood switched off (`-DEHAMM_NO_LIKELIHOOD`)
  the sampler must return the prior, `M - 1 ~ Poisson(mu)` and `S_m - 1 ~ Poisson(nu)`;
- three fixes to `sampler.cpp` found with that test (one commit each):
  1. the inner weights are normalised within each outer component in the allocation step;
  2. the number of inner components uses the inner auxiliary variable `u_m`, whose rate sums all inner weights;
  3. the rate of the outer auxiliary variable sums all outer weights, empty components included.

Prior-recovery test (`mu = 3`, `nu = 2`, Gamma shapes 0.5, n = 100):

| | mean M (expected 4) | mean S_m (expected 3) |
|---|---|---|
| original sampler | 1.55 | 2.18 |
| with the three fixes | 4.06 | 3.01 |

Run it with `Rscript tests/prior_recovery.R`; `Rscript tests/reference_outer.R` checks the target with a plain-R
implementation of the outer level.

The folder [`reproduction/`](reproduction/) reproduces the experiments of Chapter 3 of the thesis
(low back pain, simulation studies, USPS) with this sampler and with a collapsed sampler with
split-merge moves; start from its README.
