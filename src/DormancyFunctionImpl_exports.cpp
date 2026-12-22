// [[Rcpp::depends(RcppArmadillo)]]
#include <metamats/DormancyFunctionImpl.h>

// [[Rcpp::export(name="cpp_DormancyFunctionImpl_create")]]
SEXP cpp_DormancyFunctionImpl_create(SEXP base_growth_xptr, SEXP base_time_xptr,
                                      Rcpp::List dormancy_spec, bool is_growth) {
    metamats::DormancySpec spec = Rcpp::as<metamats::DormancySpec>(dormancy_spec);
    // Return as XPtr<FunctionImpl> to enable composition with other wrappers
    Rcpp::XPtr<metamats::FunctionImpl> ptr(
        new metamats::DormancyFunctionImpl(base_growth_xptr, base_time_xptr, spec, is_growth),
        true  // Release pointer on garbage collection
    );
    return ptr;
}
