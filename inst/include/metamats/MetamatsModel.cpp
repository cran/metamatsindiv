#include "MetamatsModel.h"
#include <cmath>
#include <limits>
#include <sstream>

namespace metamats {

//=============================================================================
// CONSTRUCTORS
//=============================================================================

MetamatsModel::MetamatsModel(
    const std::string& pt_growth_symbol,
    const std::string& pt_growth_package,
    bool pt_growth_is_c,
    const std::string& pt_time_symbol,
    const std::string& pt_time_package,
    bool pt_time_is_c,
    const std::string& meta_growth_symbol,
    const std::string& meta_growth_package,
    bool meta_growth_is_c,
    const std::string& meta_time_symbol,
    const std::string& meta_time_package,
    bool meta_time_is_c,
    const std::string& diss_symbol,
    const std::string& diss_package,
    bool diss_is_c,
    const arma::vec& params,
    const arma::uvec& pt_idx,
    const arma::uvec& meta_idx,
    const arma::uvec& diss_idx,
    double v_diag,
    double panel_width,
    double t_max
)
    : t_max_(t_max),
      panel_width_(panel_width),
      pt_growth_impl_(new FunctionImpl(pt_growth_symbol, pt_growth_package, pt_growth_is_c), true),
      pt_time_impl_(new FunctionImpl(pt_time_symbol, pt_time_package, pt_time_is_c), true),
      meta_growth_impl_(new FunctionImpl(meta_growth_symbol, meta_growth_package, meta_growth_is_c), true),
      meta_time_impl_(new FunctionImpl(meta_time_symbol, meta_time_package, meta_time_is_c), true),
      diss_impl_(new FunctionImpl(diss_symbol, diss_package, diss_is_c), true),
      params_(params),
      pt_idx_(pt_idx),
      meta_idx_(meta_idx),
      diss_idx_(diss_idx)
{
    if (panel_width <= 0) Rcpp::stop("panel_width must be positive");
    if (t_max <= 0)     Rcpp::stop("t_max must be positive");
    if (v_diag <= 0)    Rcpp::stop("v_diag must be positive");

    refresh_param_caches_();
    t_diag_ = compute_t_diag(v_diag);
}

MetamatsModel::MetamatsModel(
    const FunctionSpec& pt_growth,
    const FunctionSpec& pt_time,
    const FunctionSpec& meta_growth,
    const FunctionSpec& meta_time,
    const FunctionSpec& diss,
    const arma::vec& params,
    const arma::uvec& pt_idx,
    const arma::uvec& meta_idx,
    const arma::uvec& diss_idx,
    double v_diag,
    double panel_width,
    double t_max
)
    : t_max_(t_max),
      panel_width_(panel_width),
      pt_growth_impl_(new FunctionImpl(pt_growth), true),
      pt_time_impl_(new FunctionImpl(pt_time), true),
      meta_growth_impl_(new FunctionImpl(meta_growth), true),
      meta_time_impl_(new FunctionImpl(meta_time), true),
      diss_impl_(new FunctionImpl(diss), true),
      params_(params),
      pt_idx_(pt_idx),
      meta_idx_(meta_idx),
      diss_idx_(diss_idx)
{
    if (panel_width <= 0) Rcpp::stop("panel_width must be positive");
    if (t_max <= 0)     Rcpp::stop("t_max must be positive");
    if (v_diag <= 0)    Rcpp::stop("v_diag must be positive");

    refresh_param_caches_();
    t_diag_ = compute_t_diag(v_diag);
}

MetamatsModel::MetamatsModel(
    SEXP pt_growth_xptr,
    SEXP pt_time_xptr,
    SEXP meta_growth_xptr,
    SEXP meta_time_xptr,
    SEXP diss_xptr,
    const arma::vec& params,
    const arma::uvec& pt_idx,
    const arma::uvec& meta_idx,
    const arma::uvec& diss_idx,
    double v_diag,
    double panel_width,
    double t_max
)
    : t_max_(t_max),
      panel_width_(panel_width),
      pt_growth_impl_(pt_growth_xptr),
      pt_time_impl_(pt_time_xptr),
      meta_growth_impl_(meta_growth_xptr),
      meta_time_impl_(meta_time_xptr),
      diss_impl_(diss_xptr),
      params_(params),
      pt_idx_(pt_idx),
      meta_idx_(meta_idx),
      diss_idx_(diss_idx)
{
    if (panel_width <= 0) Rcpp::stop("panel_width must be positive");
    if (t_max <= 0)     Rcpp::stop("t_max must be positive");
    if (v_diag <= 0)    Rcpp::stop("v_diag must be positive");

    refresh_param_caches_();
    t_diag_ = compute_t_diag(v_diag);
}

//=============================================================================
// PARAMETER CACHE
//=============================================================================

void MetamatsModel::refresh_param_caches_() {
    pt_params_   = params_.elem(pt_idx_);
    meta_params_ = params_.elem(meta_idx_);
    diss_params_ = params_.elem(diss_idx_);
}

//=============================================================================
// DIAGNOSIS TIME COMPUTATION
//=============================================================================

double MetamatsModel::compute_t_diag(double v_diag) {
    // Sentinel t_diag = -1 breaks the circular dependency for resection models.
    return (*pt_time_impl_)(v_diag, pt_params_, 0.0, -1.0);
}

//=============================================================================
// INTEGRAND HELPER
//=============================================================================

double MetamatsModel::f_at(double t) {
    double V = (*pt_growth_impl_)(t, pt_params_, 0.0, t_diag_);
    return (*diss_impl_)(V, diss_params_, NA_REAL, NA_REAL);
}

//=============================================================================
// QUADRATURE HELPERS (stateless)
//=============================================================================

double MetamatsModel::simpson_panel(double f_a, double f_mid, double f_b, double h) {
    return (h / 6.0) * (f_a + 4.0 * f_mid + f_b);
}

double MetamatsModel::cubic_hermite_eval(
    double t,
    double t_a, double t_b,
    double N_a, double N_b,
    double f_a, double f_b
) {
    const double h  = t_b - t_a;
    const double s  = (t - t_a) / h;
    const double s2 = s * s;
    const double s3 = s2 * s;

    const double h00 =  2.0 * s3 - 3.0 * s2 + 1.0;
    const double h10 =        s3 - 2.0 * s2 + s;
    const double h01 = -2.0 * s3 + 3.0 * s2;
    const double h11 =        s3 -       s2;

    return h00 * N_a + h10 * h * f_a + h01 * N_b + h11 * h * f_b;
}

double MetamatsModel::cubic_hermite_root(
    double t_a, double t_b,
    double N_a, double N_b,
    double f_a, double f_b,
    double target
) {
    // Boundary short-circuits — cubic Hermite hits the endpoint values
    // exactly there, so no iteration is needed.
    if (target <= N_a) return t_a;
    if (target >= N_b) return t_b;

    const double h   = t_b - t_a;
    const double tol = 1e-6;  // days

    // Newton from the midpoint. Cubic Hermite is monotone when both
    // endpoint slopes are non-negative and within Fritsch-Carlson bounds;
    // for our integrand f >= 0 that almost always holds.
    double s = 0.5;
    for (int it = 0; it < 10; ++it) {
        const double s2 = s * s;
        const double s3 = s2 * s;

        const double h00 =  2.0 * s3 - 3.0 * s2 + 1.0;
        const double h10 =        s3 - 2.0 * s2 + s;
        const double h01 = -2.0 * s3 + 3.0 * s2;
        const double h11 =        s3 -       s2;

        const double p = h00 * N_a + h10 * h * f_a +
                         h01 * N_b + h11 * h * f_b;

        const double dh00 =  6.0 * s2 - 6.0 * s;
        const double dh10 =  3.0 * s2 - 4.0 * s + 1.0;
        const double dh01 = -6.0 * s2 + 6.0 * s;
        const double dh11 =  3.0 * s2 - 2.0 * s;

        // dp/dt = (dp/ds) / h
        const double dp_dt = (dh00 * N_a + dh10 * h * f_a +
                              dh01 * N_b + dh11 * h * f_b) / h;

        if (dp_dt <= 0.0) break;  // monotonicity broken; fall back to bisection

        const double t_curr = t_a + s * h;
        double t_next = t_curr - (p - target) / dp_dt;

        if (t_next < t_a) t_next = t_a;
        if (t_next > t_b) t_next = t_b;

        if (std::abs(t_next - t_curr) < tol) {
            return t_next;
        }

        s = (t_next - t_a) / h;
    }

    // Bisection fallback (monotone cubic on [t_a, t_b]).
    double s_lo = 0.0, s_hi = 1.0;
    for (int it = 0; it < 30; ++it) {
        const double s_mid = 0.5 * (s_lo + s_hi);
        const double s2    = s_mid * s_mid;
        const double s3    = s2 * s_mid;

        const double h00 =  2.0 * s3 - 3.0 * s2 + 1.0;
        const double h10 =        s3 - 2.0 * s2 + s_mid;
        const double h01 = -2.0 * s3 + 3.0 * s2;
        const double h11 =        s3 -       s2;

        const double p = h00 * N_a + h10 * h * f_a +
                         h01 * N_b + h11 * h * f_b;

        if (p < target) s_lo = s_mid;
        else            s_hi = s_mid;
    }
    return t_a + 0.5 * (s_lo + s_hi) * h;
}

//=============================================================================
// PUBLIC API
//=============================================================================

double MetamatsModel::find_threshold_time(double threshold) {
    double t_a = 0.0;
    double N_a = 0.0;
    double f_a = f_at(0.0);

    while (t_a + panel_width_ <= t_max_) {
        const double t_b   = t_a + panel_width_;
        const double t_mid = t_a + 0.5 * panel_width_;

        const double f_mid = f_at(t_mid);
        const double f_b   = f_at(t_b);

        const double dN  = simpson_panel(f_a, f_mid, f_b, panel_width_);
        const double N_b = N_a + dN;

        if (N_b >= threshold) {
            const double T_sim = cubic_hermite_root(
                t_a, t_b, N_a, N_b, f_a, f_b, threshold
            );
            return T_sim - t_diag_;
        }

        t_a = t_b;
        N_a = N_b;
        f_a = f_b;
    }

    return std::numeric_limits<double>::infinity();
}

arma::vec MetamatsModel::birth_times(double T_end_sim) {
    std::vector<double> births;
    if (!(T_end_sim > 0.0)) return arma::vec(births);

    double t_a = 0.0;
    double N_a = 0.0;
    double f_a = f_at(0.0);
    double next_k = 1.0;

    while (t_a < T_end_sim && t_a + panel_width_ <= t_max_) {
        const double t_b   = t_a + panel_width_;
        const double t_mid = t_a + 0.5 * panel_width_;

        const double f_mid = f_at(t_mid);
        const double f_b   = f_at(t_b);

        const double dN  = simpson_panel(f_a, f_mid, f_b, panel_width_);
        const double N_b = N_a + dN;

        // Every integer crossing in this panel.
        while (next_k <= N_b) {
            const double T_k = cubic_hermite_root(
                t_a, t_b, N_a, N_b, f_a, f_b, next_k
            );
            if (T_k > T_end_sim) return arma::vec(births);
            births.push_back(T_k);
            next_k += 1.0;
        }

        t_a = t_b;
        N_a = N_b;
        f_a = f_b;
    }

    return arma::vec(births);
}

double MetamatsModel::compute_N_at(double t) {
    const double sim_target = t_diag_ + t;
    if (sim_target <= 0.0) return 0.0;

    double t_a = 0.0;
    double N_a = 0.0;
    double f_a = f_at(0.0);

    while (t_a + panel_width_ <= t_max_) {
        const double t_b   = t_a + panel_width_;
        const double t_mid = t_a + 0.5 * panel_width_;

        const double f_mid = f_at(t_mid);
        const double f_b   = f_at(t_b);

        const double dN  = simpson_panel(f_a, f_mid, f_b, panel_width_);
        const double N_b = N_a + dN;

        if (sim_target <= t_b) {
            return cubic_hermite_eval(
                sim_target, t_a, t_b, N_a, N_b, f_a, f_b
            );
        }

        t_a = t_b;
        N_a = N_b;
        f_a = f_b;
    }

    // sim_target lies past the walked range — clamp to last computed N.
    return N_a;
}

double MetamatsModel::integrate_to(double stop_time) {
    return compute_N_at(stop_time);
}

arma::vec MetamatsModel::compute_N(const arma::vec& times) {
    if (times.empty()) {
        Rcpp::stop("Input vector 'times' cannot be empty");
    }

    // Sort indices once; walk panels in sim-time order, evaluate cubic
    // Hermite for every query that falls inside the current panel.
    const arma::uvec order = arma::sort_index(times);
    arma::vec result(times.n_elem, arma::fill::zeros);

    arma::uword next = 0;

    // Queries with sim_target <= 0 trivially yield N = 0 (already zero-filled).
    while (next < order.n_elem && t_diag_ + times(order(next)) <= 0.0) {
        ++next;
    }
    if (next >= order.n_elem) return result;

    double t_a = 0.0;
    double N_a = 0.0;
    double f_a = f_at(0.0);

    while (next < order.n_elem) {
        if (t_a + panel_width_ > t_max_) {
            // Walked off the integration range — remaining queries get
            // the last computed cumulative N (matches the old "clamp to
            // end of grid" behaviour of the linear interpolator).
            while (next < order.n_elem) {
                result(order(next)) = N_a;
                ++next;
            }
            return result;
        }

        const double t_b   = t_a + panel_width_;
        const double t_mid = t_a + 0.5 * panel_width_;
        const double f_mid = f_at(t_mid);
        const double f_b   = f_at(t_b);
        const double dN    = simpson_panel(f_a, f_mid, f_b, panel_width_);
        const double N_b   = N_a + dN;

        // Drain all queries falling in [t_a, t_b].
        while (next < order.n_elem) {
            const arma::uword q_idx = order(next);
            const double sim_target = t_diag_ + times(q_idx);
            if (sim_target > t_b) break;
            result(q_idx) = cubic_hermite_eval(
                sim_target, t_a, t_b, N_a, N_b, f_a, f_b
            );
            ++next;
        }

        t_a = t_b;
        N_a = N_b;
        f_a = f_b;
    }

    return result;
}

//=============================================================================
// MODEL FUNCTION EVALUATORS
//
// One-line wrappers over the FunctionImpl members. Each forwards the caller's
// arguments together with the cached per-component parameter subvector and
// t_diag_. diss_rate passes NA_REAL for birth_time / t_diag, matching the
// existing convention used by f_at() (see top of file).
//=============================================================================

double MetamatsModel::pt_volume_at(double t, double birth_time) {
    return (*pt_growth_impl_)(t, pt_params_, birth_time, t_diag_);
}

double MetamatsModel::pt_time_to_volume(double V, double birth_time) {
    return (*pt_time_impl_)(V, pt_params_, birth_time, t_diag_);
}

double MetamatsModel::meta_volume_at(double t, double birth_time) {
    return (*meta_growth_impl_)(t, meta_params_, birth_time, t_diag_);
}

double MetamatsModel::meta_time_to_volume(double V, double birth_time) {
    return (*meta_time_impl_)(V, meta_params_, birth_time, t_diag_);
}

double MetamatsModel::diss_rate(double V) {
    return (*diss_impl_)(V, diss_params_, NA_REAL, NA_REAL);
}

//=============================================================================
// PARAMETER MANAGEMENT
//=============================================================================

void MetamatsModel::set_params(const arma::vec& params) {
    params_ = params;
    refresh_param_caches_();
}

//=============================================================================
// CONFIGURATION
//=============================================================================

void MetamatsModel::set_panel_width(double step) {
    if (step <= 0) Rcpp::stop("panel_width must be positive");
    panel_width_ = step;
}

void MetamatsModel::set_t_max(double t) {
    if (t <= 0) Rcpp::stop("t_max must be positive");
    t_max_ = t;
}

void MetamatsModel::set_v_diag(double v_diag) {
    if (v_diag <= 0) Rcpp::stop("v_diag must be positive");
    t_diag_ = compute_t_diag(v_diag);
}

//=============================================================================
// VALIDATION & DEBUG
//=============================================================================

bool MetamatsModel::validate() const {
    bool valid = true;
    valid = valid && pt_growth_impl_->validate();
    valid = valid && pt_time_impl_->validate();
    valid = valid && meta_growth_impl_->validate();
    valid = valid && meta_time_impl_->validate();
    valid = valid && diss_impl_->validate();

    if (pt_idx_.max() >= params_.n_elem) valid = false;
    if (meta_idx_.max() >= params_.n_elem) valid = false;
    if (diss_idx_.max() >= params_.n_elem) valid = false;

    return valid;
}

std::string MetamatsModel::to_string() const {
    std::ostringstream oss;
    oss << "<MetamatsModel>\n";
    oss << "  panel_width: " << panel_width_ << "\n";
    oss << "  t_max: " << t_max_ << "\n";
    oss << "  t_diag: " << t_diag_ << "\n";
    oss << "  n_params: " << params_.n_elem << "\n";
    oss << "  pt_idx: [" << pt_idx_.n_elem << " indices]\n";
    oss << "  meta_idx: [" << meta_idx_.n_elem << " indices]\n";
    oss << "  diss_idx: [" << diss_idx_.n_elem << " indices]\n";
    return oss.str();
}

} // namespace metamats
