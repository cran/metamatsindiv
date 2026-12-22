// [[Rcpp::depends(RcppArmadillo)]]
#include <metamats/ResectionFunctionImpl.h>

// [[Rcpp::export(name="cpp_ResectionFunctionImpl_create")]]
SEXP cpp_ResectionFunctionImpl_create(SEXP base_growth_xptr, SEXP base_time_xptr,
                                       Rcpp::List resection_spec, bool is_growth) {
    metamats::ResectionSpec spec = Rcpp::as<metamats::ResectionSpec>(resection_spec);
    // Return as XPtr<FunctionImpl> to enable composition with other wrappers
    Rcpp::XPtr<metamats::FunctionImpl> ptr(
        new metamats::ResectionFunctionImpl(base_growth_xptr, base_time_xptr, spec, is_growth),
        true  // Release pointer on garbage collection
    );
    return ptr;
}
