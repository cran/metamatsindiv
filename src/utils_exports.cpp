// R exports for utility functions

#include <metamats/common.h>
#include <metamats/utils.h>

// [[Rcpp::export(name="cpp_diam2cell")]]
Rcpp::NumericVector cpp_diam2cell(Rcpp::NumericVector x) {
  return diam2cell(x);
}

// [[Rcpp::export(name="cpp_cell2diam")]]
Rcpp::NumericVector cpp_cell2diam(Rcpp::NumericVector x) {
  return cell2diam(x);
}
