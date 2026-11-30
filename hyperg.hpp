// hyperg.hpp -- sampler of the scale parameters (sigma) of the Hamming kernel
//
// sampler.cpp draws each sigma from its Hypergeometric Inverse Gamma (HIG)
// full conditional with bisec_hyper2(), by inverting the CDF of
// w = exp(-1/sigma) on (0, 1). This header was missing from the repository;
// the functions below are taken from hyperg2.cpp of the Hamming mixture model
// code (Argiento, Filippi-Mazzola and Paci, JASA 2025), which uses the same
// name and argument order: bisec_hyper2(mismatch shape, match shape, m, Omega).
// They are declared inline because this header is included by two .cpp files.
// Requires the GSL library (RcppGSL).
#pragma once
#include <RcppGSL.h>
#include <gsl/gsl_sf_hyperg.h>
#include <cmath>

// log of the normalising constant K(d, c, m) of the density of w
inline double norm_const2(const double d, const double c, const double m, const bool log_scale = false) {
  double z = (m - 1) / m;
  gsl_sf_result out;
  gsl_set_error_handler_off();
  int stat = gsl_sf_hyperg_2F1_e(d + c, 1, d + 2, z, &out);
  if (stat != GSL_SUCCESS) return R_NaN;
  double lK = std::log(d + 1) + (d + c) * std::log(m) - std::log(out.val);
  return log_scale ? lK : std::exp(lK);
}

// Gauss hypergeometric function 2F1(a, b; c; x)
inline double hyperg2(double a, double b, double c, double x) {
  gsl_sf_result result;
  gsl_set_error_handler_off();
  int stat = gsl_sf_hyperg_2F1_e(a, b, c, x, &result);
  if (stat != GSL_SUCCESS) {
    Rcpp::Rcout << "hypergeometric non converging\n";
    return R_NaN;
  }
  return result.val;
}

// log CDF of w, log F(u), given the log normalising constant lK
inline double lF_conK2(const double u, const double d, const double c, const double m, const double lK) {
  if (u == 0) return -INFINITY;
  if (u == 1) return 0;
  double x = u * (m - 1) / (1 + u * (m - 1));
  double app = hyperg2(1, d + c, d + 2, x);
  return lK - std::log(d + 1) + (d + 1) * std::log(u) - (d + c) * std::log(1 + u * (m - 1)) + std::log(app);
}

// inverse CDF of w by bisection: the w in (0, 1) with F(w) = Omega
inline double bisec_hyper2(const double d, const double c, const double m, const double Omega) {
  double lK = norm_const2(d, c, m, true);
  double centro = 0.5;
  double app = lF_conK2(centro, d, c, m, lK) - std::log(Omega);
  double giu, su;
  if (app < 0) { giu = 0.5; su = 1; } else { giu = 0; su = 0.5; }
  int counter = 1;
  const int max_count = 150;
  while ((su - giu) > 1e-9 && counter < max_count) {
    centro = (su + giu) / 2;
    app = lF_conK2(centro, d, c, m, lK) - std::log(Omega);
    if (app < 0) giu = centro; else su = centro;
    counter++;
  }
  if (counter == max_count)
    Rcpp::Rcout << "Warning: the bisection algorithm reached the maximum number of iterations\n";
  return centro;
}
