#ifndef METAMATS_MODEL_H
#define METAMATS_MODEL_H

// =============================================================================
// WARNING: This header is exported to inst/include/metamats/MetamatsModel.h
// Any changes here MUST be manually copied to the exported header!
// =============================================================================

#include "common.h"
#include "FunctionImpl.h"

namespace metamats {

/**
 * @class MetamatsModel
 * @brief Numerical integration for metastatic progression modeling
 *
 * Computes the expected number of metastases N(t) by integrating the
 * dissemination rate d(V(τ)) over time.
 *
 * Integration uses fixed-width Simpson's 1/3 rule on panels of width
 * `panel_width_`. Threshold crossings (find_threshold_time) are refined in
 * the crossing panel with a cubic Hermite interpolant whose root is
 * located by Newton iteration; the cubic uses (N, f) at both panel
 * endpoints so no extra integrand evaluations are needed.
 *
 * Design follows Iwata et al. (2000) model.
 */
class MetamatsModel {
protected:
    //=========================================================================
    // STATE ACCESSIBLE TO DERIVED INTEGRATION CLASSES
    //=========================================================================
    // The closed-form derived classes (e.g. GompertzPowerLawModel) read
    // these directly when overriding the integration methods. Kept protected
    // so the base class still controls how they are mutated (via set_*
    // and refresh_param_caches_).

    double t_max_;           // Maximum integration time (days)
    double t_diag_;          // Time from PT birth to diagnosis (days)

    // Pre-extracted from params_ via the *_idx_ vectors. Refreshed by
    // refresh_param_caches_() whenever params_ or any idx_ vector changes,
    // so derived integration methods can read them without re-indexing.
    arma::vec pt_params_;    // params_.elem(pt_idx_)   - PT growth params
    arma::vec meta_params_;  // params_.elem(meta_idx_) - meta growth params
    arma::vec diss_params_;  // params_.elem(diss_idx_) - dissemination params

private:
    //=========================================================================
    // BASE-ONLY CONFIGURATION
    //=========================================================================
    double panel_width_;     // Simpson integration panel width (days)

    //=========================================================================
    // MODEL FUNCTIONS (FunctionImpl composition)
    //
    // Stored as XPtr rather than by value: FunctionImpl is polymorphic
    // (Resection/Dormancy wrappers override operator()), and a by-value
    // member would slice any such wrapper back down to base behaviour.
    // XPtr also lets the string/spec-based constructors share the exact
    // same storage as the xptr-based constructor below, which reuses an
    // already-resolved FunctionImpl (e.g. a Resection/Dormancy composite)
    // built on the R side instead of re-resolving a symbol name for it.
    //=========================================================================
    Rcpp::XPtr<FunctionImpl> pt_growth_impl_;    // V(t) - primary tumor growth
    Rcpp::XPtr<FunctionImpl> pt_time_impl_;      // t(V) - inverse, time to reach volume
    Rcpp::XPtr<FunctionImpl> meta_growth_impl_;  // V(t) - metastasis growth
    Rcpp::XPtr<FunctionImpl> meta_time_impl_;    // t(V) - inverse for metastasis
    Rcpp::XPtr<FunctionImpl> diss_impl_;         // d(V) - dissemination rate

    //=========================================================================
    // PARAMETERS (unified vector with indices)
    //=========================================================================
    arma::vec params_;       // Single shared parameter vector
    arma::uvec pt_idx_;      // Indices for PT growth params
    arma::uvec meta_idx_;    // Indices for meta growth params
    arma::uvec diss_idx_;    // Indices for dissemination params

    /**
     * Rebuild pt_params_ / meta_params_ / diss_params_ from params_ and idx_.
     * Must be called after any mutation of params_ or any idx_ vector.
     */
    void refresh_param_caches_();

    //=========================================================================
    // PRIVATE HELPERS
    //=========================================================================

    /**
     * Compute diagnosis time from diagnosis volume
     * Uses sentinel value -1 for t_diag to avoid circular dependency
     * (the resection-aware time function reads t_diag and would otherwise
     * recurse on itself when computing it).
     * @param v_diag Primary tumor volume at diagnosis
     * @return Time from PT birth to diagnosis
     */
    double compute_t_diag(double v_diag);

    /**
     * Simpson's 1/3 rule on a single panel of width h.
     * @return (h / 6) * (f_a + 4*f_mid + f_b)
     */
    static double simpson_panel(double f_a, double f_mid, double f_b, double h);

    /**
     * Cubic Hermite interpolant p(t) on [t_a, t_b] with
     *   p(t_a)  = N_a,  p(t_b)  = N_b,
     *   p'(t_a) = f_a,  p'(t_b) = f_b.
     * @return p(t) — value at the query point.
     */
    static double cubic_hermite_eval(
        double t,
        double t_a, double t_b,
        double N_a, double N_b,
        double f_a, double f_b
    );

    /**
     * Solve cubic Hermite p(t) = target on [t_a, t_b] using Newton from the
     * midpoint, with bracket clamping and a bisection fallback. Caller is
     * expected to provide a panel that brackets the crossing (N_a < target
     * <= N_b); boundary cases short-circuit to the endpoint.
     */
    static double cubic_hermite_root(
        double t_a, double t_b,
        double N_a, double N_b,
        double f_a, double f_b,
        double target
    );

    /**
     * Composed integrand f(t) = diss(V_pt(t)) using cached parameter
     * subvectors. The hot inner call.
     */
    double f_at(double t);

public:
    //=========================================================================
    // CONSTRUCTORS
    //=========================================================================

    // Default construction is forbidden — every MetamatsModel must be
    // bound to a concrete set of model functions and parameters.
    MetamatsModel() = delete;

    /**
     * Full constructor with all parameters
     * @param v_diag Primary tumor volume at diagnosis (used to compute t_diag)
     */
    MetamatsModel(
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
     * FunctionSpec-based constructor
     * @param v_diag Primary tumor volume at diagnosis (used to compute t_diag)
     */
    MetamatsModel(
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
     * XPtr-based constructor: reuses FunctionImpl objects already resolved
     * on the R side, rather than re-resolving a symbol/package name.
     *
     * This is the only constructor that works correctly for growth
     * functions composed via with_resection()/with_dormancy(): those are
     * backed by a ResectionFunctionImpl/DormancyFunctionImpl subclass that
     * exists only as a runtime-built object (no registered C symbol), so
     * they must be passed through by pointer rather than looked up by name.
     *
     * @param pt_growth_xptr   SEXP external pointer to a FunctionImpl (or
     *                         subclass) for PT growth V(t)
     * @param pt_time_xptr     SEXP external pointer for PT inverse t(V)
     * @param meta_growth_xptr SEXP external pointer for metastasis growth V(t)
     * @param meta_time_xptr   SEXP external pointer for metastasis inverse t(V)
     * @param diss_xptr        SEXP external pointer for dissemination d(V)
     * @param v_diag Primary tumor volume at diagnosis (used to compute t_diag)
     */
    MetamatsModel(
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
    );

    // Special members: explicitly defaulted so the implicit move ops are
    // not suppressed by the user-declared destructor. Destructor is virtual
    // because the integration methods below are polymorphic — deleting a
    // derived instance through a base pointer must call the derived dtor.
    MetamatsModel(const MetamatsModel&)            = default;
    MetamatsModel& operator=(const MetamatsModel&) = default;
    MetamatsModel(MetamatsModel&&)                 = default;
    MetamatsModel& operator=(MetamatsModel&&)      = default;
    virtual ~MetamatsModel()                       = default;

    //=========================================================================
    // CORE COMPUTATION — virtual so derived classes can substitute
    // model-specific closed-form integration (see make_metamats_model()
    // in GompertzPowerLawModel.h for the dispatch).
    //=========================================================================

    /**
     * Wrapper: Get final N value at a single time point
     *
     * @param stop_time Time to integrate to (in clinical time)
     * @return N(stop_time) - final value only
     */
    virtual double integrate_to(double stop_time);

    /**
     * Compute N(t) at specified time points.
     *
     * Sorts the query times once and performs a single forward Simpson
     * walk, evaluating the cubic Hermite interpolant inside each panel
     * for any query times that fall within it. No dense grid is stored.
     *
     * @param times Vector of query time points (in clinical time)
     * @return Vector of N values at each time point
     */
    virtual arma::vec compute_N(const arma::vec& times);

    /**
     * Compute N at a single time point.
     *
     * Walks Simpson panels forward and, when the target sim-time falls
     * inside the current panel, returns the cubic Hermite interpolated
     * N value at that point.
     *
     * @param t Query time (in clinical time)
     * @return N(t) value
     */
    virtual double compute_N_at(double t);

    /**
     * Find time when N first crosses a threshold.
     *
     * Walks fixed-width Simpson panels from sim-time 0. On the panel
     * where cumulative N first reaches `threshold`, solves the cubic
     * Hermite p(t) = threshold via Newton from the panel midpoint
     * (no extra integrand evaluations).
     *
     * @param threshold Target N value to find crossing for
     * @return Time when N first reaches threshold (clinical time), or
     *         infinity if never crossed within [0, t_max] (sim time).
     */
    virtual double find_threshold_time(double threshold);

    /**
     * Birth times of the metastases: the sim times T_k at which N first
     * reaches k = 1, 2, ..., floor(N(T_end)).
     *
     * One forward Simpson walk; every integer crossing inside a panel is
     * located with the panel's cubic Hermite interpolant (same accuracy as
     * find_threshold_time, no extra integrand evaluations).
     *
     * @param T_end_sim End of the window (sim time, from PT birth). The walk
     *                  also stops at t_max.
     * @return Increasing vector of birth times (sim time); empty if fewer
     *         than one metastasis is born by T_end_sim.
     */
    virtual arma::vec birth_times(double T_end_sim);

    //=========================================================================
    // MODEL FUNCTION EVALUATORS
    //
    // Thin wrappers over the internal FunctionImpl members. Expose each of
    // the five model functions (PT growth & inverse, metastasis growth &
    // inverse, dissemination) for direct evaluation by callers. Parameters
    // are taken from the cached per-component subvectors; t_diag is taken
    // from the cached t_diag_ (or NA_REAL where the function does not use
    // it, matching existing internal convention).
    //=========================================================================

    /**
     * Primary tumor volume at clinical time `t`.
     *
     * @param t          Query time
     * @param birth_time PT birth time on the clinical clock (default 0.0)
     * @return V_pt(t)
     */
    double pt_volume_at(double t, double birth_time = 0.0);

    /**
     * Clinical time at which PT reaches a given volume.
     *
     * @param V          Target volume
     * @param birth_time PT birth time on the clinical clock (default 0.0)
     * @return t such that V_pt(t) = V
     */
    double pt_time_to_volume(double V, double birth_time = 0.0);

    /**
     * Volume of a single metastatic clone at clinical time `t`, given the
     * clinical time at which it was seeded.
     *
     * @param t          Query time
     * @param birth_time Seeding (birth) time of the metastasis on the
     *                   clinical clock
     * @return V_meta(t)
     */
    double meta_volume_at(double t, double birth_time);

    /**
     * Time for a single metastatic clone born at `birth_time` to reach a
     * given volume.
     *
     * @param V          Target volume
     * @param birth_time Seeding (birth) time of the metastasis on the
     *                   clinical clock
     * @return t such that V_meta(t) = V
     */
    double meta_time_to_volume(double V, double birth_time);

    /**
     * Dissemination rate at primary volume `V`.
     *
     * @param V Primary tumor volume
     * @return d(V)
     */
    double diss_rate(double V);

    //=========================================================================
    // PARAMETER MANAGEMENT
    //=========================================================================

    /**
     * Set parameters
     */
    void set_params(const arma::vec& params);

    /**
     * Get current parameters
     */
    const arma::vec& params() const { return params_; }

    //=========================================================================
    // CONFIGURATION
    //=========================================================================

    void set_panel_width(double step);
    void set_t_max(double t);

    /**
     * Set diagnosis volume and recompute t_diag
     *
     * Updates the internal t_diag value by computing it from the new v_diag.
     * Useful for population modeling where integrators are reused across patients.
     *
     * @param v_diag Primary tumor volume at diagnosis (must be positive)
     */
    void set_v_diag(double v_diag);

    double panel_width() const { return panel_width_; }
    double t_max() const { return t_max_; }
    double t_diag() const { return t_diag_; }

    //=========================================================================
    // VALIDATION & DEBUG
    //=========================================================================

    bool validate() const;
    std::string to_string() const;
};

} // namespace metamats

#endif // METAMATS_MODEL_H
