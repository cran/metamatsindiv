#include "FunctionImpl.h"
#include <stdexcept>

namespace metamats {

FunctionImpl::FunctionImpl(const std::string& symbol, const std::string& package, bool is_c)
    : symbol_(symbol), package_(canonical_package(package)), is_c_(is_c)
{
    if (is_c_) {
        Rcpp::Environment pkg_env = Rcpp::Environment::namespace_env("metamatsindiv");
        Rcpp::Function check_fn = pkg_env["check_exported_function"];
        bool exists = Rcpp::as<bool>(check_fn(symbol_, package_));
        if (!exists) {
            throw std::runtime_error("Could not find C function '" + symbol_ +
                                     "' in package '" + package_ + "'");
        }
        cached_c_ptr_ = (ModelFun) R_GetCCallable(package_.c_str(), symbol_.c_str());
    } else {
        bool found = false;
        if (package_.empty()) {
            Rcpp::Environment global = Rcpp::Environment::global_env();
            if (global.exists(symbol_.c_str())) {
                SEXP obj = global[symbol_.c_str()];
                if (Rf_isFunction(obj)) {
                    cached_r_func_ = obj;
                    found = true;
                }
            }
        } else {
            Rcpp::Environment pkg = Rcpp::Environment::namespace_env(package_.c_str());
            if (pkg.exists(symbol_.c_str())) {
                SEXP obj = pkg[symbol_.c_str()];
                if (Rf_isFunction(obj)) {
                    cached_r_func_ = obj;
                    found = true;
                }
            }
        }
        if (!found) {
            throw std::runtime_error("Could not find R function '" + symbol_ +
                                     "' in package '" + package_ + "'");
        }
    }
}

FunctionImpl::FunctionImpl(const FunctionSpec& spec)
    : FunctionImpl(spec.symbol, spec.package, spec.is_c) {}

bool FunctionImpl::validate() const {
    return is_c_ ? (cached_c_ptr_ != nullptr) :
                   (cached_r_func_ != R_NilValue && Rf_isFunction(cached_r_func_));
}

double FunctionImpl::operator()(double x, const arma::vec& param,
                                double birth_time, double t_diag) {
    if (is_c_) {
        return cached_c_ptr_(x, param, birth_time, t_diag);
    }
    // R fallback: scalar invocation of the cached R function. Slow but
    // correct; used when Resection/Dormancy wrappers compose over an
    // R-backed base.
    Rcpp::NumericVector x_vec     = Rcpp::NumericVector::create(x);
    Rcpp::NumericVector bt_vec    = Rcpp::NumericVector::create(birth_time);
    Rcpp::NumericVector td_vec    = Rcpp::NumericVector::create(t_diag);
    Rcpp::NumericVector param_vec = Rcpp::wrap(param);
    Rcpp::Function f(cached_r_func_);
    Rcpp::NumericVector result = Rcpp::as<Rcpp::NumericVector>(
        f(x_vec, param_vec, bt_vec, td_vec)
    );
    return result[0];
}

Rcpp::NumericVector FunctionImpl::scalar_loop(
    const Rcpp::NumericVector& x,
    const Rcpp::NumericVector& param,
    const Rcpp::NumericVector& birth_time,
    const Rcpp::NumericVector& t_diag
) {
    const R_xlen_t n = x.size();
    Rcpp::NumericVector out(n);

    arma::vec param_local = Rcpp::as<arma::vec>(param);

    const R_xlen_t bt_n = birth_time.size();
    const R_xlen_t td_n = t_diag.size();
    const double bt_fallback = bt_n > 0 ? birth_time[0] : NA_REAL;
    const double td_fallback = td_n > 0 ? t_diag[0]     : NA_REAL;

    for (R_xlen_t i = 0; i < n; ++i) {
        double bt = (bt_n == n) ? birth_time[i] : bt_fallback;
        double td = (td_n == n) ? t_diag[i]     : td_fallback;
        out[i] = (*this)(x[i], param_local, bt, td);
    }
    return out;
}

Rcpp::NumericVector FunctionImpl::call_vector(
    const Rcpp::NumericVector& x,
    const Rcpp::NumericVector& param,
    const Rcpp::NumericVector& birth_time,
    const Rcpp::NumericVector& t_diag
) {
    if (is_c_) {
        return scalar_loop(x, param, birth_time, t_diag);
    }
    // R path: single vectorized call preserves R's natural vectorization.
    Rcpp::Function f(cached_r_func_);
    return Rcpp::as<Rcpp::NumericVector>(
        f(x, param, birth_time, t_diag)
    );
}

std::string FunctionImpl::to_string() const {
    std::string type_str = is_c_ ? "C" : "R";
    return "<FunctionImpl> " + type_str + ": `" + symbol_ + "` from `" + package_ + "`";
}

} // namespace metamats
