#include "GompertzPowerLawModel.h"
#include "utils.h"
#include <boost/math/special_functions/expint.hpp>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <limits>

namespace metamats {

//=============================================================================
// CLOSED-FORM HELPERS
//
// For Gompertz growth V(t) = exp(α(1 - e^{-βt})/β) with β = α/log(K), and
// power-law dissemination d(V) = µ·V^γ, the integral
//
//   N(T) = ∫₀ᵀ d(V(s)) ds = (µ/β) · e^a · [ E_1(a · e^{-βT}) − E_1(a) ]
//
// where a = γα/β = γ·log(K), and E_1(z) = ∫_z^∞ e^{-t}/t dt is the
// exponential integral. E_1 is provided by boost::math::expint(1, x).
//=============================================================================

namespace {
// Safe wrapper around boost::math::expint for the E_1 branch.
//
// boost throws std::domain_error on E_1(0); when β·T is large enough that
// e^{-β·T} underflows to 0 (β·T ≳ 708), the argument here becomes exactly 0
// and the throw escapes Rcpp's std::exception catch as "c++ exception
// (unknown reason)" on macOS where boost::wrapexcept's typeinfo has hidden
// visibility across DSO boundaries.
//
// For very small positive x the series E_1(x) = -γ - log(x) - Σ_{n≥1}(-x)^n/(n·n!)
// is dominated by the -γ - log(x) terms (subsequent terms < x = 1e-300),
// so we switch to the asymptotic when boost would either throw or underflow.
inline double safe_E1(double x) {
    if (!(x > 0.0)) {
        // x == 0 (post-underflow) or NaN: E_1 → +∞ as x → 0+.
        return std::numeric_limits<double>::infinity();
    }
    constexpr double tiny = 1e-300;  // well above smallest normal double
    if (x < tiny) {
        constexpr double euler_gamma = 0.5772156649015329;
        return -std::log(x) - euler_gamma;
    }
    return boost::math::expint(1, x);
}
} // anonymous namespace

double GompertzPowerLawModel::N_closed_form(double T_sim) const {
    if (T_sim <= 0.0) return 0.0;

    // pt_params_ = (alpha, K), diss_params_ = (mu) or (mu, gamma)
    const double alpha = pt_params_(0);
    const double K     = pt_params_(1);
    const double mu    = diss_params_(0);
    const double gamma = (diss_params_.n_elem >= 2) ? diss_params_(1) : 1.0;

    // Guard against degenerate parameters (would otherwise NaN through Boost)
    if (alpha <= 0.0 || K <= 1.0 || mu <= 0.0) return 0.0;

    const double log_K = std::log(K);
    const double beta  = alpha / log_K;
    if (beta <= 0.0) return 0.0;

    const double a = gamma * log_K;  // == gamma * alpha / beta
    // gamma = 0: d(V) = mu whatever the size, and the E_1 form below would be
    // 0 * (Inf - Inf).
    if (a == 0.0) return mu * T_sim;
    const double x = a * std::exp(-beta * T_sim);

    // E_1(x) for x in (0, a]; safe_E1 falls back to the asymptotic when
    // x underflows so we never feed boost a zero argument.
    const double E1_x = safe_E1(x);
    const double E1_a = safe_E1(a);

    return (mu / beta) * std::exp(a) * (E1_x - E1_a);
}

double GompertzPowerLawModel::resection_T_sim() const {
    if (pt_params_.n_elem >= 3) {
        return t_diag_ + pt_params_(2);
    }
    return std::numeric_limits<double>::infinity();
}

double GompertzPowerLawModel::post_resection_rate() const {
    // Only partial resection, pt_params_ = (alpha, K, t_resection,
    // remaining_fraction), keeps a PT after T_res: its diameter is scaled by
    // remaining_fraction and its volume then stays constant
    // (growth_gompertz_alpha_K_partial_resection), so it seeds at a constant
    // rate mu * V_res^gamma.
    if (pt_params_.n_elem < 4) return 0.0;

    const double alpha = pt_params_(0);
    const double K     = pt_params_(1);
    const double mu    = diss_params_(0);
    const double gamma = (diss_params_.n_elem >= 2) ? diss_params_(1) : 1.0;
    if (alpha <= 0.0 || K <= 1.0 || mu <= 0.0) return 0.0;

    const double beta  = alpha / std::log(K);
    const double T_res = std::max(resection_T_sim(), 0.0);
    const double V_at  = std::exp(alpha * (1.0 - std::exp(-beta * T_res)) / beta);
    const double V_res = diam2cell(cell2diam(V_at) * pt_params_(3));

    return V_res > 0.0 ? mu * std::pow(V_res, gamma) : 0.0;
}

double GompertzPowerLawModel::N_total(double T_sim) const {
    const double T = std::min(T_sim, t_max_);
    if (T <= 0.0) return 0.0;

    const double T_res = resection_T_sim();
    if (T <= T_res) return N_closed_form(T);
    return N_closed_form(T_res) + post_resection_rate() * (T - T_res);
}

double GompertzPowerLawModel::find_T_sim_closed_form(double k) const {
    // Boundary cases for k.
    if (k <= 0.0) return 0.0;

    // After a partial resection N grows linearly: invert it directly.
    const double T_res = resection_T_sim();
    const double rate  = post_resection_rate();
    if (rate > 0.0 && T_res < t_max_) {
        const double N_res = N_closed_form(T_res);
        if (k > N_res) {
            const double T = T_res + (k - N_res) / rate;
            return T <= t_max_ ? T : std::numeric_limits<double>::infinity();
        }
    }

    const double alpha = pt_params_(0);
    const double K     = pt_params_(1);
    const double mu    = diss_params_(0);
    const double gamma = (diss_params_.n_elem >= 2) ? diss_params_(1) : 1.0;

    if (alpha <= 0.0 || K <= 1.0 || mu <= 0.0) {
        return std::numeric_limits<double>::infinity();
    }

    const double log_K = std::log(K);
    const double beta  = alpha / log_K;
    if (beta <= 0.0) return std::numeric_limits<double>::infinity();

    const double a = gamma * log_K;

    // N at the end of the dissemination window -- t_max_, or the PT
    // resection time if earlier (dissemination stops there) -- is the
    // largest reachable value of N. If k exceeds it, the threshold is never
    // crossed. Below, "tmax" stands for that window end.
    const double T_end = std::min(t_max_, resection_T_sim());
    if (T_end <= 0.0) return std::numeric_limits<double>::infinity();

    // gamma = 0: N(T) = mu * T.
    if (a == 0.0) {
        const double T = k / mu;
        return T <= T_end ? T : std::numeric_limits<double>::infinity();
    }

    const double x_at_tmax = a * std::exp(-beta * T_end);
    const double E1_a       = safe_E1(a);
    const double E1_x_tmax  = safe_E1(x_at_tmax);
    const double N_at_tmax  = (mu / beta) * std::exp(a) * (E1_x_tmax - E1_a);

    if (!std::isfinite(N_at_tmax) || k > N_at_tmax) {
        return std::numeric_limits<double>::infinity();
    }

    // Invert N(T) = k:
    //   target := E_1(x) = E_1(a) + k·β / (µ·e^a)
    //   T_sim  = -log(x / a) / β
    // E_1 is strictly decreasing on (0, ∞), so the root x ∈ (x_at_tmax, a).
    const double target = E1_a + k * beta / (mu * std::exp(a));

    // Initial guess: geometric midpoint of (x_at_tmax, a) — better than
    // arithmetic midpoint when the bracket spans many orders of magnitude.
    const double x = solve_E1(target, x_at_tmax, a, std::sqrt(x_at_tmax * a));

    return -std::log(x / a) / beta;
}

double GompertzPowerLawModel::solve_E1(double target, double x_lo, double a,
                                       double x0) {
    // Newton on u = log(x): g(u) = E_1(e^u) - target, g'(u) = -e^{-x}, so
    //   u <- u + (E_1(x) - target) · e^{x}.
    // For small x, E_1(x) ≈ -γ - u is nearly linear in u, so this converges
    // in a few steps from anywhere in the bracket, even when it spans
    // hundreds of orders of magnitude (large t_max). Newton on x itself only
    // grows x by a factor (1 + diff) per step from the far left and could
    // stop after 30 iterations far from the root.
    constexpr double x_floor = 1e-300;  // x_lo underflows to 0 for β·T > ~745
    const double u_lo = std::log(std::max(x_lo, x_floor));
    const double u_hi = std::log(a);
    double u = std::log(std::min(std::max(x0, x_floor), a));
    const double tol = 1e-13;

    for (int it = 0; it < 100; ++it) {
        const double x    = std::exp(u);
        const double diff = safe_E1(x) - target;
        if (std::abs(diff) < tol * (std::abs(target) + tol)) break;

        double u_next = u + diff * std::exp(x);

        // Clamp to the bracket.
        if (u_next > u_hi) u_next = 0.5 * (u + u_hi);
        if (u_next < u_lo) u_next = 0.5 * (u + u_lo);

        if (std::abs(u_next - u) < tol) {
            u = u_next;
            break;
        }
        u = u_next;
    }
    return std::exp(u);
}

arma::vec GompertzPowerLawModel::birth_times(double T_end_sim) {
    std::vector<double> births;
    const double T_res = resection_T_sim();

    // Gompertz phase, up to the resection (if any).
    const double T_cap = std::min({T_end_sim, t_max_, T_res});
    const double N_cap = (T_cap > 0.0) ? N_closed_form(T_cap) : 0.0;
    if (std::isfinite(N_cap) && N_cap >= 1.0) {
        // N_cap >= 1 implies non-degenerate parameters (N_closed_form
        // returns 0 otherwise), so beta > 0 below.
        const double alpha = pt_params_(0);
        const double K     = pt_params_(1);
        const double mu    = diss_params_(0);
        const double gamma = (diss_params_.n_elem >= 2) ? diss_params_(1) : 1.0;
        const double log_K = std::log(K);
        const double beta  = alpha / log_K;
        const double a     = gamma * log_K;
        const double n     = std::floor(N_cap);
        births.reserve(static_cast<std::size_t>(n));

        // gamma = 0: N(T) = mu * T, births evenly spaced.
        if (a == 0.0) {
            for (double k = 1.0; k <= n; k += 1.0) births.push_back(k / mu);
        } else {
            const double x_end = a * std::exp(-beta * T_cap);
            const double E1_a  = safe_E1(a);
            const double scale = beta / (mu * std::exp(a));

            // Roots decrease in x as k grows: warm-start each solve from the
            // previous root, which is to the right of the next one.
            double x = a;
            for (double k = 1.0; k <= n; k += 1.0) {
                x = solve_E1(E1_a + k * scale, x_end, a, x);
                births.push_back(-std::log(x / a) / beta);
            }
        }
    }

    // Constant seeding after a partial resection.
    const double T_post = std::min(T_end_sim, t_max_);
    const double rate   = post_resection_rate();
    if (rate > 0.0 && T_post > T_res) {
        const double N_res = N_closed_form(std::max(T_res, 0.0));
        const double N_end = N_res + rate * (T_post - T_res);
        for (double k = std::floor(N_res) + 1.0; k <= N_end; k += 1.0) {
            births.push_back(T_res + (k - N_res) / rate);
        }
    }

    return arma::vec(births);
}

//=============================================================================
// VIRTUAL OVERRIDES — convert clinical-time API to sim-time, then dispatch
// to the closed-form helpers. Output semantics match the base class.
//=============================================================================

double GompertzPowerLawModel::find_threshold_time(double threshold) {
    const double T_sim = find_T_sim_closed_form(threshold);
    if (!std::isfinite(T_sim)) {
        return std::numeric_limits<double>::infinity();
    }
    return T_sim - t_diag_;
}

double GompertzPowerLawModel::compute_N_at(double t) {
    const double T_sim = t_diag_ + t;
    if (T_sim <= 0.0) return 0.0;
    // Clamped to t_max_ to match the base class's "walk stops at t_max_"
    // behaviour; split at the PT resection time.
    return N_total(T_sim);
}

double GompertzPowerLawModel::integrate_to(double stop_time) {
    return compute_N_at(stop_time);
}

arma::vec GompertzPowerLawModel::compute_N(const arma::vec& times) {
    if (times.empty()) {
        Rcpp::stop("Input vector 'times' cannot be empty");
    }
    arma::vec result(times.n_elem);
    for (arma::uword i = 0; i < times.n_elem; ++i) {
        result(i) = compute_N_at(times(i));
    }
    return result;
}

//=============================================================================
// FACTORY
//=============================================================================

namespace {

// True iff (pt_growth, diss) describe Gompertz alpha-K growth × power-law
// (or proportional) dissemination, both as C++ functions registered in the
// metamats package. The factory falls back to the base Simpson integrator
// for any other combination.
//
// Opt-out via env var METAMATS_DISABLE_CLOSED_FORM=1 (or any non-empty
// value): useful for A/B benchmarks of closed-form vs base Simpson on
// the same workload, and as an escape hatch if a regression is suspected.
bool is_gompertz_power_law(
    const FunctionSpec& pt_growth,
    const FunctionSpec& diss
) {
    const char* opt_out = std::getenv("METAMATS_DISABLE_CLOSED_FORM");
    if (opt_out != nullptr && opt_out[0] != '\0') return false;

    if (!pt_growth.is_c || pt_growth.package != "metamatsindiv") return false;
    // Complete resection keeps the same closed form, truncated at the
    // resection time (see resection_T_sim()); partial resection adds a
    // linear term from the constant residual PT (see post_resection_rate()).
    if (pt_growth.symbol != "growth_gompertz_alpha_K" &&
        pt_growth.symbol != "growth_gompertz_alpha_K_resection" &&
        pt_growth.symbol != "growth_gompertz_alpha_K_partial_resection") {
        return false;
    }

    if (!diss.is_c || diss.package != "metamatsindiv")           return false;
    if (diss.symbol != "diss_proportional" &&
        diss.symbol != "diss_gamma") {
        return false;
    }
    return true;
}

} // anonymous namespace

std::unique_ptr<MetamatsModel> make_metamats_model(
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
) {
    if (is_gompertz_power_law(pt_growth, diss)) {
        return std::unique_ptr<MetamatsModel>(new GompertzPowerLawModel(
            pt_growth, pt_time, meta_growth, meta_time, diss,
            params, pt_idx, meta_idx, diss_idx,
            v_diag, panel_width, t_max
        ));
    }
    return std::unique_ptr<MetamatsModel>(new MetamatsModel(
        pt_growth, pt_time, meta_growth, meta_time, diss,
        params, pt_idx, meta_idx, diss_idx,
        v_diag, panel_width, t_max
    ));
}

std::unique_ptr<MetamatsModel> make_metamats_model(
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
) {
    const FunctionSpec pt_growth(pt_growth_symbol, pt_growth_package, pt_growth_is_c);
    const FunctionSpec diss(diss_symbol, diss_package, diss_is_c);

    if (is_gompertz_power_law(pt_growth, diss)) {
        return std::unique_ptr<MetamatsModel>(new GompertzPowerLawModel(
            pt_growth_symbol, pt_growth_package, pt_growth_is_c,
            pt_time_symbol,   pt_time_package,   pt_time_is_c,
            meta_growth_symbol, meta_growth_package, meta_growth_is_c,
            meta_time_symbol,   meta_time_package,   meta_time_is_c,
            diss_symbol,        diss_package,        diss_is_c,
            params, pt_idx, meta_idx, diss_idx,
            v_diag, panel_width, t_max
        ));
    }
    return std::unique_ptr<MetamatsModel>(new MetamatsModel(
        pt_growth_symbol, pt_growth_package, pt_growth_is_c,
        pt_time_symbol,   pt_time_package,   pt_time_is_c,
        meta_growth_symbol, meta_growth_package, meta_growth_is_c,
        meta_time_symbol,   meta_time_package,   meta_time_is_c,
        diss_symbol,        diss_package,        diss_is_c,
        params, pt_idx, meta_idx, diss_idx,
        v_diag, panel_width, t_max
    ));
}

std::unique_ptr<MetamatsModel> make_metamats_model(
    const FunctionSpec& pt_growth_spec,
    SEXP pt_growth_xptr,
    SEXP pt_time_xptr,
    SEXP meta_growth_xptr,
    SEXP meta_time_xptr,
    const FunctionSpec& diss_spec,
    SEXP diss_xptr,
    const arma::vec& params,
    const arma::uvec& pt_idx,
    const arma::uvec& meta_idx,
    const arma::uvec& diss_idx,
    double v_diag,
    double panel_width,
    double t_max
) {
    if (is_gompertz_power_law(pt_growth_spec, diss_spec)) {
        return std::unique_ptr<MetamatsModel>(new GompertzPowerLawModel(
            pt_growth_xptr, pt_time_xptr, meta_growth_xptr, meta_time_xptr, diss_xptr,
            params, pt_idx, meta_idx, diss_idx,
            v_diag, panel_width, t_max
        ));
    }
    return std::unique_ptr<MetamatsModel>(new MetamatsModel(
        pt_growth_xptr, pt_time_xptr, meta_growth_xptr, meta_time_xptr, diss_xptr,
        params, pt_idx, meta_idx, diss_idx,
        v_diag, panel_width, t_max
    ));
}

} // namespace metamats
