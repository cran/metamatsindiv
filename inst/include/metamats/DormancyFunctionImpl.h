#ifndef DORMANCY_FUNCTION_IMPL_H
#define DORMANCY_FUNCTION_IMPL_H

#include "common.h"
#include "FunctionImpl.h"
#include "DormancySpec.h"

namespace metamats {

/**
 * @class DormancyFunctionImpl
 * @brief Wraps a base growth/time function with dormancy behavior
 *
 * This class inherits from FunctionImpl and overrides the scalar operator()
 * to apply dormancy logic. Enables composition with other wrappers.
 *
 * Two instances are created per wrapped model:
 * - is_growth_=true: shifts age by tau for growth
 * - is_growth_=false: adds tau to time result
 */
class DormancyFunctionImpl : public FunctionImpl {
private:
    Rcpp::XPtr<FunctionImpl> base_growth_;
    Rcpp::XPtr<FunctionImpl> base_time_;
    DormancySpec spec_;
    bool is_growth_;  // true = growth wrapper, false = time wrapper

    // Private helper methods
    double apply_growth_dormancy(double x, const arma::vec& param,
                                 double birth_time, double t_diag);
    double apply_time_dormancy(double x, const arma::vec& param,
                               double birth_time, double t_diag);

public:
    /**
     * Constructor
     * @param base_growth_xptr External pointer to base growth FunctionImpl
     * @param base_time_xptr External pointer to base time FunctionImpl
     * @param spec Dormancy specification (tau parameter index)
     * @param is_growth If true, applies growth dormancy logic; if false, time logic
     */
    DormancyFunctionImpl(SEXP base_growth_xptr, SEXP base_time_xptr,
                         const DormancySpec& spec, bool is_growth);

    /**
     * Override scalar operator() to apply dormancy logic
     *
     * For growth (is_growth_=true):
     * - Shifts age by dormancy period: growth(x - tau)
     *
     * For time (is_growth_=false):
     * - Adds dormancy to result: time_to_growth(x) + tau
     */
    double operator()(double x, const arma::vec& param,
                      double birth_time = NA_REAL,
                      double t_diag = NA_REAL) override;

    /**
     * R-boundary vector helper. Element-wise scalar-loops through the
     * virtual operator() above.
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

#endif // DORMANCY_FUNCTION_IMPL_H
