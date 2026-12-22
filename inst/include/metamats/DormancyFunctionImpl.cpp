// [[Rcpp::depends(RcppArmadillo)]]
#include "DormancyFunctionImpl.h"

namespace metamats {

DormancyFunctionImpl::DormancyFunctionImpl(
    SEXP base_growth_xptr, SEXP base_time_xptr,
    const DormancySpec& spec, bool is_growth)
    : FunctionImpl(),
      base_growth_(base_growth_xptr), base_time_(base_time_xptr),
      spec_(spec), is_growth_(is_growth) {}

double DormancyFunctionImpl::operator()(double x, const arma::vec& param,
                                         double birth_time, double t_diag) {
    if (is_growth_) {
        return apply_growth_dormancy(x, param, birth_time, t_diag);
    }
    return apply_time_dormancy(x, param, birth_time, t_diag);
}

double DormancyFunctionImpl::apply_growth_dormancy(
    double x, const arma::vec& param, double birth_time, double t_diag
) {
    double tau = param[spec_.tau_idx - 1];
    return (*base_growth_)(x - tau, param, birth_time, t_diag);
}

double DormancyFunctionImpl::apply_time_dormancy(
    double x, const arma::vec& param, double birth_time, double t_diag
) {
    double tau = param[spec_.tau_idx - 1];
    return (*base_time_)(x, param, birth_time, t_diag) + tau;
}

Rcpp::NumericVector DormancyFunctionImpl::call_vector(
    const Rcpp::NumericVector& x,
    const Rcpp::NumericVector& param,
    const Rcpp::NumericVector& birth_time,
    const Rcpp::NumericVector& t_diag
) {
    return scalar_loop(x, param, birth_time, t_diag);
}

bool DormancyFunctionImpl::validate() const {
    return base_growth_.get() != nullptr && base_time_.get() != nullptr &&
           base_growth_->validate() && base_time_->validate();
}

} // namespace metamats
