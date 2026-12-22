// Growth model functions for metamats
// Native scalar implementations — no Rcpp types; callable from the
// MetamatsModel hot loop with zero per-step allocation.

#include <algorithm>
#include <cmath>
#include <R_ext/Arith.h>
#include "models-growth.h"
#include "utils.h"

namespace metamats {

// =============================================================================
// GOMPERTZ GROWTH (alpha, beta parametrization) - base implementation
// =============================================================================
// V(t) = exp(alpha * (1 - exp(-beta * t)) / beta)

double growth_gompertz_alpha_beta(double x, const arma::vec& param,
                                  double /*birth_time*/, double /*t_diag*/) {
    double alpha = param[0];
    double beta  = param[1];
    double t = x > 0.0 ? x : 0.0;
    return std::exp(alpha * (1.0 - std::exp(-beta * t)) / beta);
}

// Time to reach size V:
// t(V) = -log(1 - beta * log(V) / alpha) / beta
// The tumor never reaches its carrying capacity K = exp(alpha / beta):
// +Inf for V >= K (the formula would give NaN above K).
double time_gompertz_alpha_beta(double x, const arma::vec& param,
                                double /*birth_time*/, double /*t_diag*/) {
    double alpha = param[0];
    double beta  = param[1];
    double size = x > 1.0 ? x : 1.0;
    double u = 1.0 - beta * std::log(size) / alpha;
    if (!(u > 0.0)) return R_PosInf;
    return -std::log(u) / beta;
}


// =============================================================================
// GOMPERTZ GROWTH (alpha, K parametrization)
// =============================================================================
// Conversion: beta = alpha / log(K)

double growth_gompertz_alpha_K(double x, const arma::vec& param,
                               double birth_time, double t_diag) {
    double alpha = param[0];
    double K     = param[1];
    double beta  = alpha / std::log(K);
    arma::vec ab = {alpha, beta};
    return growth_gompertz_alpha_beta(x, ab, birth_time, t_diag);
}

double time_gompertz_alpha_K(double x, const arma::vec& param,
                             double birth_time, double t_diag) {
    double alpha = param[0];
    double K     = param[1];
    double beta  = alpha / std::log(K);
    arma::vec ab = {alpha, beta};
    return time_gompertz_alpha_beta(x, ab, birth_time, t_diag);
}


// =============================================================================
// GOMPERTZ GROWTH WITH DORMANCY (alpha, K, tau parametrization)
// =============================================================================
// Growth is shifted by dormancy period tau

double growth_gompertz_dormancy_alpha_K_tau(double x, const arma::vec& param,
                                            double birth_time, double t_diag) {
    double alpha = param[0];
    double K     = param[1];
    double tau   = param[2];
    double beta  = alpha / std::log(K);
    arma::vec ab = {alpha, beta};
    return growth_gompertz_alpha_beta(x - tau, ab, birth_time, t_diag);
}

double time_gompertz_dormancy_alpha_K_tau(double x, const arma::vec& param,
                                          double birth_time, double t_diag) {
    double alpha = param[0];
    double K     = param[1];
    double tau   = param[2];
    double beta  = alpha / std::log(K);
    arma::vec ab = {alpha, beta};
    return time_gompertz_alpha_beta(x, ab, birth_time, t_diag) + tau;
}


// =============================================================================
// GOMPERTZ GROWTH WITH RESECTION (alpha, K, t_resection parametrization)
// =============================================================================
// Tumor is completely removed at t_resection (in clinical time)
// clinical_time = birth_time + x - t_diag
// For PT: birth_time = 0, so clinical_time = x - t_diag

double growth_gompertz_alpha_K_resection(double x, const arma::vec& param,
                                         double birth_time, double t_diag) {
    double alpha       = param[0];
    double K           = param[1];
    double t_resection = param[2];
    double beta        = alpha / std::log(K);
    arma::vec ab       = {alpha, beta};

    double growth_val = growth_gompertz_alpha_beta(x, ab, birth_time, t_diag);

    double bt = ISNA(birth_time) ? 0.0 : birth_time;
    double td = ISNA(t_diag)     ? 0.0 : t_diag;
    double clinical_time = bt + x - td;

    return clinical_time <= t_resection ? growth_val : 0.0;
}

double time_gompertz_alpha_K_resection(double x, const arma::vec& param,
                                       double birth_time, double t_diag) {
    double alpha       = param[0];
    double K           = param[1];
    double t_resection = param[2];
    double beta        = alpha / std::log(K);
    arma::vec ab       = {alpha, beta};

    double ttg = time_gompertz_alpha_beta(x, ab, birth_time, t_diag);

    // t_diag < 0 (or NA) means we are computing get_t_diag() — skip the cap
    // to break the circular dependency.
    double td = ISNA(t_diag) ? -1.0 : t_diag;
    if (td < 0.0) return ttg;

    // Sizes not reached before the resection are never reached afterwards
    // (the PT is removed, or shrunk and then constant).
    double bt = ISNA(birth_time) ? 0.0 : birth_time;
    double age_at_resection = t_resection + td - bt;
    return ttg <= age_at_resection ? ttg : R_PosInf;
}


// =============================================================================
// GOMPERTZ GROWTH WITH PARTIAL RESECTION
// =============================================================================
// Tumor diameter is reduced by remaining_fraction at t_resection (in clinical time).
// new_volume = diam2cell(cell2diam(old_volume) * remaining_fraction)

double growth_gompertz_alpha_K_partial_resection(double x, const arma::vec& param,
                                                 double birth_time, double t_diag) {
    double alpha              = param[0];
    double K                  = param[1];
    double t_resection        = param[2];
    double remaining_fraction = param[3];
    double beta               = alpha / std::log(K);
    arma::vec ab              = {alpha, beta};

    double growth_val = growth_gompertz_alpha_beta(x, ab, birth_time, t_diag);

    double bt = ISNA(birth_time) ? 0.0 : birth_time;
    double td = ISNA(t_diag)     ? 0.0 : t_diag;
    double clinical_time = bt + x - td;

    if (clinical_time <= t_resection) return growth_val;

    double age_at_resection  = t_resection + td - bt;
    double vol_at_resection  = growth_gompertz_alpha_beta(age_at_resection, ab,
                                                          birth_time, t_diag);
    return diam2cell(cell2diam(vol_at_resection) * remaining_fraction);
}

double time_gompertz_alpha_K_partial_resection(double x, const arma::vec& param,
                                               double birth_time, double t_diag) {
    double alpha       = param[0];
    double K           = param[1];
    double t_resection = param[2];
    // param[3] (remaining_fraction) not used in time_to_growth
    double beta        = alpha / std::log(K);
    arma::vec ab       = {alpha, beta};

    double ttg = time_gompertz_alpha_beta(x, ab, birth_time, t_diag);

    double td = ISNA(t_diag) ? -1.0 : t_diag;
    if (td < 0.0) return ttg;

    // Sizes not reached before the resection are never reached afterwards
    // (the PT is removed, or shrunk and then constant).
    double bt = ISNA(birth_time) ? 0.0 : birth_time;
    double age_at_resection = t_resection + td - bt;
    return ttg <= age_at_resection ? ttg : R_PosInf;
}


// =============================================================================
// GOMPERTZ GROWTH WITH A PAUSE (alpha, K, pause_start, pause_end)
// =============================================================================
// The growth clock stops between the clinical times pause_start and pause_end
// (e.g. a treatment that holds metastatic growth). A tumor born at
// simulation time birth_time has, at age x, grown for x minus the part of the
// pause it has gone through. With t_diag < 0 (or NA) clinical time is
// undefined and there is no pause, as for the resection functions.

// Pause window in age coordinates, clipped to after birth: [s, e], s <= e.
static void pause_window(const arma::vec& param, double birth_time, double t_diag,
                         double& s, double& e) {
    double bt = ISNA(birth_time) ? 0.0 : birth_time;
    double q0 = param[2] + t_diag - bt;
    double q1 = param[3] + t_diag - bt;
    s = q0 > 0.0 ? q0 : 0.0;
    e = q1 > s ? q1 : s;
}

double growth_gompertz_alpha_K_pause(double x, const arma::vec& param,
                                     double birth_time, double t_diag) {
    double alpha = param[0];
    double K     = param[1];
    arma::vec ab = {alpha, alpha / std::log(K)};

    double td = ISNA(t_diag) ? -1.0 : t_diag;
    if (td < 0.0) return growth_gompertz_alpha_beta(x, ab, birth_time, t_diag);

    double s, e;
    pause_window(param, birth_time, td, s, e);
    double in_pause = std::min(x, e) - s;
    double age = x - (in_pause > 0.0 ? in_pause : 0.0);
    return growth_gompertz_alpha_beta(age, ab, birth_time, t_diag);
}

double time_gompertz_alpha_K_pause(double x, const arma::vec& param,
                                   double birth_time, double t_diag) {
    double alpha = param[0];
    double K     = param[1];
    arma::vec ab = {alpha, alpha / std::log(K)};

    double ttg = time_gompertz_alpha_beta(x, ab, birth_time, t_diag);

    double td = ISNA(t_diag) ? -1.0 : t_diag;
    if (td < 0.0) return ttg;

    // Sizes reached before the pause starts are unaffected; later ones are
    // reached the length of the pause (after birth) later.
    double s, e;
    pause_window(param, birth_time, td, s, e);
    return ttg <= s ? ttg : ttg + (e - s);
}

} // namespace metamats
