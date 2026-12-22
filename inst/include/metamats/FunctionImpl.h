#ifndef METAMATS_FUNCTION_IMPL_H
#define METAMATS_FUNCTION_IMPL_H

// =============================================================================
// WARNING: This header is exported to inst/include/metamats/FunctionImpl.h
// Any changes here MUST be manually copied to the exported header!
// =============================================================================

#include "common.h"
#include "FunctionSpec.h"

namespace metamats {

// Native scalar function pointer type for model functions.
// `arma::vec` for param preserves length (required for the R-backed path),
// while remaining zero-copy for the C path because it can view memory that
// the caller owns (e.g., an `arma::vec` cached in MetamatsModel).
typedef double (*ModelFun)(
    double x,
    const arma::vec& param,
    double birth_time,   // NA_REAL when unused
    double t_diag        // NA_REAL when unused
);

/**
 * @class FunctionImpl
 * @brief Dispatch to either a registered C function or an R closure.
 *
 * The scalar operator() is the primary entry point used by MetamatsModel's
 * hot loop. For C-backed functions the call is allocation-free. For R-backed
 * functions the scalar path wraps in length-1 SEXP vectors (slow but
 * correct — used only when composing Resection/Dormancy over an R base).
 *
 * call_vector is the Rcpp boundary helper, used only by the [[Rcpp::export]]
 * wrapper in FunctionImpl_exports.cpp. It dispatches: C -> scalar loop,
 * R -> single vectorized Rcpp::Function call.
 */
class FunctionImpl {
private:
    std::string symbol_;
    std::string package_;
    bool is_c_                = false;
    ModelFun cached_c_ptr_    = nullptr;
    SEXP cached_r_func_       = R_NilValue;

protected:
    // Default ctor is for subclass init lists only (Resection/Dormancy
    // wrappers must call some base ctor; they don't use the base's
    // resolution machinery, so this empty state is fine for them).
    FunctionImpl() = default;

    Rcpp::NumericVector scalar_loop(
        const Rcpp::NumericVector& x,
        const Rcpp::NumericVector& param,
        const Rcpp::NumericVector& birth_time,
        const Rcpp::NumericVector& t_diag
    );

public:
    FunctionImpl(const std::string& symbol, const std::string& package, bool is_c);
    FunctionImpl(const FunctionSpec& spec);

    // Special members: explicitly defaulted. The user-declared destructor
    // would otherwise suppress the implicit move ops, decaying every
    // std::move into a copy.
    FunctionImpl(const FunctionImpl&)            = default;
    FunctionImpl& operator=(const FunctionImpl&) = default;
    FunctionImpl(FunctionImpl&&)                 = default;
    FunctionImpl& operator=(FunctionImpl&&)      = default;
    virtual ~FunctionImpl()                      = default;

    virtual double operator()(
        double x,
        const arma::vec& param,
        double birth_time = NA_REAL,
        double t_diag = NA_REAL
    );

    virtual Rcpp::NumericVector call_vector(
        const Rcpp::NumericVector& x,
        const Rcpp::NumericVector& param,
        const Rcpp::NumericVector& birth_time,
        const Rcpp::NumericVector& t_diag
    );

    virtual bool validate() const;
    std::string to_string() const;

    const std::string& symbol() const { return symbol_; }
    const std::string& package() const { return package_; }
    bool is_c() const { return is_c_; }
};

} // namespace metamats

#endif // METAMATS_FUNCTION_IMPL_H
