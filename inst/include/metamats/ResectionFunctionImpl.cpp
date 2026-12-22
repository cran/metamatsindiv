// [[Rcpp::depends(RcppArmadillo)]]
#include <R_ext/Arith.h>
#include "ResectionFunctionImpl.h"
#include "utils.h"

namespace metamats {

ResectionFunctionImpl::ResectionFunctionImpl(
    SEXP base_growth_xptr, SEXP base_time_xptr,
    const ResectionSpec& spec, bool is_growth)
    : FunctionImpl(),
      base_growth_(base_growth_xptr), base_time_(base_time_xptr),
      spec_(spec), is_growth_(is_growth) {}

double ResectionFunctionImpl::operator()(double x, const arma::vec& param,
                                          double birth_time, double t_diag) {
    if (is_growth_) {
        return apply_growth_resection(x, param, birth_time, t_diag);
    }
    return apply_time_resection(x, param, birth_time, t_diag);
}

double ResectionFunctionImpl::apply_growth_resection(
    double x, const arma::vec& param, double birth_time, double t_diag
) {
    // spec_.*_idx are 1-based (R convention) — convert to 0-based.
    double t_resection = param[spec_.t_resection_idx - 1];

    double growth_val = (*base_growth_)(x, param, birth_time, t_diag);

    double bt = ISNA(birth_time) ? 0.0 : birth_time;
    double td = ISNA(t_diag)     ? 0.0 : t_diag;
    double clinical_time = bt + x - td;

    if (spec_.type == ResectionType::COMPLETE) {
        return clinical_time <= t_resection ? growth_val : 0.0;
    }

    // PARTIAL: reduce size by remaining_fraction at t_resection
    if (clinical_time <= t_resection) return growth_val;

    double remaining_fraction = param[spec_.remaining_fraction_idx - 1];
    double age_at_resection   = t_resection + td - bt;
    double vol_at_resection   = (*base_growth_)(age_at_resection, param,
                                                birth_time, t_diag);
    return diam2cell(cell2diam(vol_at_resection) * remaining_fraction);
}

double ResectionFunctionImpl::apply_time_resection(
    double x, const arma::vec& param, double birth_time, double t_diag
) {
    double ttg = (*base_time_)(x, param, birth_time, t_diag);

    // t_diag < 0 or NA means we're computing get_t_diag() itself — skip the cap.
    double td = ISNA(t_diag) ? -1.0 : t_diag;
    if (td < 0.0) return ttg;

    double t_resection = param[spec_.t_resection_idx - 1];
    double bt = ISNA(birth_time) ? 0.0 : birth_time;
    double age_at_resection = t_resection + td - bt;
    // Sizes not reached before the resection are never reached afterwards
    // (the tumor is removed, or shrunk and then constant).
    return ttg <= age_at_resection ? ttg : R_PosInf;
}

Rcpp::NumericVector ResectionFunctionImpl::call_vector(
    const Rcpp::NumericVector& x,
    const Rcpp::NumericVector& param,
    const Rcpp::NumericVector& birth_time,
    const Rcpp::NumericVector& t_diag
) {
    // Always scalar-loop through the virtual operator() so the resection
    // logic applies per-element. Base classes may have a faster R path,
    // but the resection wrapper semantics are element-wise.
    return scalar_loop(x, param, birth_time, t_diag);
}

bool ResectionFunctionImpl::validate() const {
    return base_growth_.get() != nullptr && base_time_.get() != nullptr &&
           base_growth_->validate() && base_time_->validate();
}

} // namespace metamats
