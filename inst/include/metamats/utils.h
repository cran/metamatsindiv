// Utility functions for metamats

#ifndef UTILS_H
#define UTILS_H

#include "common.h"
#include <cmath>

// Two flavors are provided for each conversion:
//   - scalar `double` overloads inside `namespace metamats` — preferred
//     inside C++ hot paths (no allocation, no Rcpp).
//   - `Rcpp::NumericVector` overloads at namespace scope — used only at
//     the R boundary by R-exported wrappers.
// The sign of the input is preserved in both cases (negative diameters
// arise as intermediate values inside partial-resection algebra).

namespace metamats {

// Convert tumor diameter (mm) to cell count
// Formula: N = (π/6) × d³ × 10⁶
inline double diam2cell(double d) {
  double sign_val = (d >= 0) ? 1.0 : -1.0;
  return sign_val * (M_PI / 6.0) * std::pow(std::abs(d), 3.0) * 1e06;
}

// Convert cell count to tumor diameter (mm)
// Formula: d = (6N / π × 10⁻⁶)^(1/3)
inline double cell2diam(double n) {
  double sign_val = (n >= 0) ? 1.0 : -1.0;
  return sign_val * std::pow(6.0 * std::abs(n) * 1e-06 / M_PI, 1.0/3.0);
}

} // namespace metamats

// Vector overloads at R boundary: used by R-exported wrappers only.
// Works for both scalars (single-element vectors) and vectors.
inline Rcpp::NumericVector diam2cell(const Rcpp::NumericVector& x) {
  int n = x.size();
  Rcpp::NumericVector result(n);
  for (int i = 0; i < n; i++) result[i] = metamats::diam2cell(x[i]);
  return result;
}

inline Rcpp::NumericVector cell2diam(const Rcpp::NumericVector& x) {
  int n = x.size();
  Rcpp::NumericVector result(n);
  for (int i = 0; i < n; i++) result[i] = metamats::cell2diam(x[i]);
  return result;
}

#endif
