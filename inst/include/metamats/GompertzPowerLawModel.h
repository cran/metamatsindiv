#ifndef METAMATS_GOMPERTZ_POWER_LAW_MODEL_H
#define METAMATS_GOMPERTZ_POWER_LAW_MODEL_H

// =============================================================================
// WARNING: This header is hardlinked to inst/include/metamats/GompertzPowerLawModel.h
// Any changes are visible in both locations automatically (same inode).
// =============================================================================

#include "common.h"
#include "FunctionSpec.h"
#include "MetamatsModel.h"
#include <memory>

namespace metamats {

/**
 * @class GompertzPowerLawModel
 * @brief Closed-form integration for Gompertz growth × power-law dissemination.
 *
 * Substitutes the base class's fixed-width Simpson walk with the closed-form
 * expression derived for V_pt(t) = exp(α(1 - e^{-βt})/β) (Gompertz alpha-K
 * parametrisation with β = α/log(K)) and d(V) = µ·V^γ (power-law, with γ=1
 * for the proportional special case).
 *
 *     N(T) = (µ/β) · e^a · [ E_1(a · e^{-βT}) − E_1(a) ]
 *
 *     where a = γα/β = γ·log(K)
 *
 * E_1 is the exponential integral; we use boost::math::expint(1, x).
 *
 * `find_threshold_time(k)` inverts the formula via Newton on E_1:
 *     E_1(x) = E_1(a) + k·β / (µ·e^a),
 *     T_sim  = -log(x / a) / β.
 *
 * Activated by the `make_metamats_model` factory when the function symbols
 * match (`growth_gompertz_alpha_K`, `diss_proportional` or `diss_gamma`,
 * both from package `metamats` and registered as C++). For every other
 * combination the factory returns a base MetamatsModel.
 */
class GompertzPowerLawModel : public MetamatsModel {
public:
    // Reuse base constructors verbatim — the closed-form code reads its
    // parameters from the same pt_params_ / diss_params_ caches the base
    // populates from the unified params vector via refresh_param_caches_().
    using MetamatsModel::MetamatsModel;

    // Polymorphic overrides — all four delegate to the closed-form helpers.
    double integrate_to(double stop_time) override;
    arma::vec compute_N(const arma::vec& times) override;
    double compute_N_at(double t) override;
    double find_threshold_time(double threshold) override;
    arma::vec birth_times(double T_end_sim) override;

private:
    // Solve E_1(x) = target for x in [x_lo, a] by Newton on log(x) from x0.
    // E_1(e^u) is convex and decreasing in u, so Newton converges from any
    // start in the bracket; birth_times() warm-starts it from the previous
    // root.
    static double solve_E1(double target, double x_lo, double a, double x0);

    // Cumulative N at sim-time T_sim, capped to a non-negative result.
    // Returns 0 if T_sim <= 0 or parameters degenerate.
    double N_closed_form(double T_sim) const;

    // Invert N_total(T_sim) = k: Newton on E_1 before the resection, linear
    // after a partial one. Returns +infinity if k is not reached by t_max_.
    double find_T_sim_closed_form(double k) const;

    // Sim time at which the primary tumor is resected, or +infinity without
    // resection. With growth_gompertz_alpha_K_resection the PT parameters are
    // (alpha, K, t_resection), t_resection in clinical time, so
    // T_res = t_diag + t_resection: past it the PT is gone and dissemination
    // stops. growth_gompertz_alpha_K_partial_resection adds
    // remaining_fraction as a 4th parameter (see post_resection_rate()).
    double resection_T_sim() const;

    // Dissemination rate after a partial resection: the residual PT has the
    // constant volume V_res (diameter scaled by remaining_fraction), so it
    // seeds at mu * V_res^gamma. 0 without resection or for a complete one.
    double post_resection_rate() const;

    // N at sim time T_sim, clamped to t_max_:
    //   N_closed_form(T)                                  for T <= T_res,
    //   N_closed_form(T_res) + rate * (T - T_res)         after it.
    double N_total(double T_sim) const;
};

//=========================================================================
// FACTORY
//=========================================================================

/**
 * Build a MetamatsModel (or a closed-form-specialised subclass) based on
 * the function symbols supplied. Returns ownership via unique_ptr so
 * polymorphism works through the base pointer.
 *
 * Currently dispatches to GompertzPowerLawModel when:
 *   - pt_growth.symbol  ∈ { "growth_gompertz_alpha_K",
 *                           "growth_gompertz_alpha_K_resection" (complete),
 *                           "growth_gompertz_alpha_K_partial_resection" }
 *   - pt_growth.package == "metamatsindiv"
 *   - pt_growth.is_c    == true
 *   - diss.symbol       ∈ { "diss_proportional", "diss_gamma" }
 *   - diss.package      == "metamatsindiv"
 *   - diss.is_c         == true
 * Otherwise returns a plain MetamatsModel.
 */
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
);

/**
 * String-based overload, mirroring MetamatsModel's other constructor.
 */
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
);

/**
 * XPtr-based overload: reuses FunctionImpl objects already resolved on the
 * R side (e.g. Resection/Dormancy composites, which have no registered C
 * symbol and so cannot be re-resolved by name). `pt_growth_spec`/`diss_spec`
 * are still needed — separately from the xptrs — purely to decide whether
 * the closed-form GompertzPowerLawModel applies; construction itself always
 * goes through the xptrs.
 */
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
);

} // namespace metamats

#endif // METAMATS_GOMPERTZ_POWER_LAW_MODEL_H
