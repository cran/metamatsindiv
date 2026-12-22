#ifndef RESECTION_FUNCTION_IMPL_H
#define RESECTION_FUNCTION_IMPL_H

#include "common.h"
#include "FunctionImpl.h"
#include "ResectionSpec.h"

namespace metamats {

/**
 * @class ResectionFunctionImpl
 * @brief Wraps a base growth/time function with resection behavior
 *
 * This class inherits from FunctionImpl and overrides the scalar operator()
 * to apply resection logic. Enables composition with other wrappers.
 *
 * Two instances are created per wrapped model:
 * - is_growth_=true: applies resection to growth output
 * - is_growth_=false: applies resection cap to time output
 */
class ResectionFunctionImpl : public FunctionImpl {
private:
    Rcpp::XPtr<FunctionImpl> base_growth_;
    Rcpp::XPtr<FunctionImpl> base_time_;
    ResectionSpec spec_;
    bool is_growth_;  // true = growth wrapper, false = time wrapper

    // Private helper methods
    double apply_growth_resection(double x, const arma::vec& param,
                                  double birth_time, double t_diag);
    double apply_time_resection(double x, const arma::vec& param,
                                double birth_time, double t_diag);

public:
    /**
     * Constructor
     * @param base_growth_xptr External pointer to base growth FunctionImpl
     * @param base_time_xptr External pointer to base time FunctionImpl
     * @param spec Resection specification (type, parameter indices)
     * @param is_growth If true, applies growth resection logic; if false, time logic
     */
    ResectionFunctionImpl(SEXP base_growth_xptr, SEXP base_time_xptr,
                          const ResectionSpec& spec, bool is_growth);

    /**
     * Override scalar operator() to apply resection logic
     *
     * For growth (is_growth_=true):
     * - COMPLETE: returns 0 after t_resection
     * - PARTIAL: returns reduced size after t_resection
     *
     * For time (is_growth_=false):
     * - Caps time_to_growth at age_at_resection
     * - Bypasses cap if t_diag < 0 (circular dependency avoidance,
     *   used while computing t_diag itself)
     */
    double operator()(double x, const arma::vec& param,
                      double birth_time = NA_REAL,
                      double t_diag = NA_REAL) override;

    /**
     * R-boundary vector helper. Always element-wise scalar-loops through
     * the virtual operator() above, since resection semantics are per-element.
     */
    Rcpp::NumericVector call_vector(
        const Rcpp::NumericVector& x,
        const Rcpp::NumericVector& param,
        const Rcpp::NumericVector& birth_time,
        const Rcpp::NumericVector& t_diag
    ) override;

    /**
     * Override: the base class's validate() checks the symbol-resolution
     * caches (cached_c_ptr_/cached_r_func_), which this wrapper never
     * populates (it uses FunctionImpl's protected default ctor). Validity
     * here instead means both wrapped base functions resolved successfully.
     */
    bool validate() const override;
};

} // namespace metamats

#endif // RESECTION_FUNCTION_IMPL_H
