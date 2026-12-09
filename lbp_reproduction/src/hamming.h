// Copied unchanged from src/hamming.h of the branch pmatuan of alehhu/hamming-mixture-model
// (HaMM-SEP-C package): log I (Hamming marginal), log V (MFM prior), lookup tables.
// Hamming normalising constants, cluster-count priors, and their lookup tables.
#pragma once
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace hamm {
constexpr double neg_inf = -std::numeric_limits<double>::infinity();

inline double logaddexp(double a, double b) {
  if (a == neg_inf) return b;
  if (b == neg_inf) return a;
  return a > b ? a + std::log1p(std::exp(b - a)) : b + std::log1p(std::exp(a - b));
}

inline double logsumexp(const double* values, int n) {
  double largest = neg_inf;
  for (int i = 0; i < n; ++i) largest = std::max(largest, values[i]);
  if (largest == neg_inf) return largest;
  double sum = 0;
  for (int i = 0; i < n; ++i) sum += std::exp(values[i] - largest);
  return largest + std::log(sum);
}

inline double log_I_series(double m, double v, double w, double z) {
  double sum = 1, term = 1, correction = 0, log_scale = 0;
  for (long k = 0; k < 200000000L; ++k) {
    const double ratio = (v + w + k) / (w + 2.0 + k) * z;
    term *= ratio;
    const double increment = term - correction;  // Kahan compensated sum
    const double next = sum + increment;
    correction = (next - sum) - increment;
    sum = next;
    if (sum > 1e250) {
      sum *= 1e-250;
      term *= 1e-250;
      correction *= 1e-250;
      log_scale += 250.0 * 2.302585092994045684;
    }
    const double bound = std::max(ratio, z);
    if (bound < 1 && term * bound / (1 - bound) < 1e-17 * sum) break;
  }
  return -(v + w) * std::log(m) - std::log1p(w) + std::log(sum) + log_scale;
}

inline double log_I(double m, double v, double w) {
  if (!(v > 0 && w > -1 && m >= 1)) return std::numeric_limits<double>::quiet_NaN();
  if (m < 1.5) return -std::log1p(w);
  const double z = (m - 1) / m;
  const double peak = ((v + w) * z - (w + 2)) / (1 - z);
  if (peak <= 100) return log_I_series(m, v, w, z);
  return -(w + 1) * std::log(m - 1) + R::lbeta(w + 1, v - 1) +
         R::pbeta(z, w + 1, v - 1, true, true);
}

inline double log_V(int n, int k, double gamma, double lambda) {
  if (n == 0 && k == 0) return 0;
  if (k < 1 || k > n) return neg_inf;
  if (lambda == 0) return k == 1 ? std::lgamma(gamma) - std::lgamma(gamma + n) : neg_inf;
  const double log_lambda = std::log(lambda), log_tol = std::log(1e-17);
  double sum = neg_inf;
  for (long components = k; components < 100000000L; ++components) {
    const double M = components;
    const double term = std::lgamma(M + 1) - std::lgamma(M - k + 1) + std::lgamma(gamma * M) -
      std::lgamma(gamma * M + n) + (M - 1) * log_lambda - lambda - std::lgamma(M);
    sum = logaddexp(sum, term);
    const double ratio = (M + 1) / (M + 1 - k) * lambda / M;
    if (ratio < 1 && term + std::log(ratio) - std::log1p(-ratio) < sum + log_tol) break;
  }
  return sum;
}

class LogRTable {
  std::vector<double> entries;
  static size_t row(int size) { return size_t(size) * (size_t(size) + 1) / 2; }
public:
  LogRTable(int m, double v, double w, int n) : entries(row(n + 1)) {
    const double base = log_I(m, v, w);
    for (int size = 0; size <= n; ++size)
      for (int a = 0; a <= size; ++a)
        entries[row(size) + a] = log_I(m, v + a, w + (size - a)) - base;
  }
  double operator()(int size, int matches) const { return entries[row(size) + matches]; }
};

struct LogVCache {
  double gamma, lambda;
  std::vector<std::vector<double>> rows;

  double operator()(int n, int k) {
    if (k > n || k < 0) return neg_inf;
    auto& row = rows[n];
    if (row.size() <= size_t(k)) row.resize(k + 1, std::numeric_limits<double>::quiet_NaN());
    if (std::isnan(row[k])) row[k] = log_V(n, k, gamma, lambda);
    return row[k];
  }
};
}  // namespace hamm
