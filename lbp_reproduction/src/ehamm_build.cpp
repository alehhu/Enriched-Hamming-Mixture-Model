// Single translation unit for the conditional E-HaMM sampler of this
// repository (the files in its root folder, with the corrections of the
// sampler-fixes branch). Rcpp::sourceCpp() compiles one file, so the class
// files are included here and run_mcmc_cpp() is re-exported as ehamm_mcmc().
// The root folder is reached through the include path set by
// R/run_conditional.R; none of its files is modified.
// [[Rcpp::depends(RcppGSL)]]
// [[Rcpp::plugins(cpp17)]]
#include <numeric>
#include "labels.cpp"
#include "sampler.cpp"
#include "enriched_hamming_centerfixed_class.cpp"

// [[Rcpp::export]]
List ehamm_mcmc(NumericMatrix Y, IntegerVector m_init, IntegerVector s_init,
                NumericVector w_un_init, NumericVector q_un_init,
                NumericMatrix center_init, NumericMatrix sigma_init,
                int M_init, IntegerVector S_init, IntegerVector attrsize,
                NumericVector v_init, NumericVector w_init, int burnin,
                int totiter, double mu, double nu, double sig_m, double sig_s,
                bool verbose = false) {
  return run_mcmc_cpp(Y, m_init, s_init, w_un_init, q_un_init, center_init,
                      sigma_init, M_init, S_init, attrsize, v_init, w_init,
                      burnin, totiter, mu, nu, sig_m, sig_s, verbose);
}
