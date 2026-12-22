#include <metamats/FunctionImpl.h>

// [[Rcpp::export(name="cpp_FunctionImpl_create")]]
SEXP FunctionImpl_create(std::string symbol, std::string package, bool is_c) {
    metamats::FunctionImpl* impl = new metamats::FunctionImpl(symbol, package, is_c);
    Rcpp::XPtr<metamats::FunctionImpl> ptr(impl, true);
    return ptr;
}

// [[Rcpp::export(name="cpp_FunctionImpl_call")]]
Rcpp::NumericVector FunctionImpl_call(
    SEXP xptr,
    Rcpp::NumericVector x,
    Rcpp::NumericVector param,
    Rcpp::NumericVector birth_time,
    Rcpp::NumericVector t_diag
) {
    Rcpp::XPtr<metamats::FunctionImpl> impl(xptr);
    return impl->call_vector(x, param, birth_time, t_diag);
}

// [[Rcpp::export(name="cpp_FunctionImpl_validate")]]
bool FunctionImpl_validate(SEXP xptr) {
    Rcpp::XPtr<metamats::FunctionImpl> impl(xptr);
    return impl->validate();
}

// [[Rcpp::export(name="cpp_FunctionImpl_is_c")]]
bool FunctionImpl_is_c(SEXP xptr) {
    Rcpp::XPtr<metamats::FunctionImpl> impl(xptr);
    return impl->is_c();
}

// [[Rcpp::export(name="cpp_FunctionImpl_symbol")]]
std::string FunctionImpl_symbol(SEXP xptr) {
    Rcpp::XPtr<metamats::FunctionImpl> impl(xptr);
    return impl->symbol();
}

// [[Rcpp::export(name="cpp_FunctionImpl_package")]]
std::string FunctionImpl_package(SEXP xptr) {
    Rcpp::XPtr<metamats::FunctionImpl> impl(xptr);
    return impl->package();
}

// [[Rcpp::export(name="cpp_FunctionImpl_to_string")]]
std::string FunctionImpl_to_string(SEXP xptr) {
    Rcpp::XPtr<metamats::FunctionImpl> impl(xptr);
    return impl->to_string();
}
