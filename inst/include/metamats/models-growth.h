// Growth model functions for metamats
// Contains Gompertz (various parametrizations) growth and inverse-time models

#ifndef MODELS_GROWTH_H
#define MODELS_GROWTH_H

#include "common.h"

namespace metamats {

// =============================================================================
// GOMPERTZ GROWTH (alpha, beta parametrization) - base
// =============================================================================

double growth_gompertz_alpha_beta(double x, const arma::vec& param,
                                  double birth_time, double t_diag);

double time_gompertz_alpha_beta(double x, const arma::vec& param,
                                double birth_time, double t_diag);

// =============================================================================
// GOMPERTZ GROWTH (alpha, K parametrization)
// =============================================================================

double growth_gompertz_alpha_K(double x, const arma::vec& param,
                               double birth_time, double t_diag);

double time_gompertz_alpha_K(double x, const arma::vec& param,
                             double birth_time, double t_diag);

// =============================================================================
// GOMPERTZ GROWTH WITH DORMANCY (alpha, K, tau parametrization)
// =============================================================================

double growth_gompertz_dormancy_alpha_K_tau(double x, const arma::vec& param,
                                            double birth_time, double t_diag);

double time_gompertz_dormancy_alpha_K_tau(double x, const arma::vec& param,
                                          double birth_time, double t_diag);

// =============================================================================
// GOMPERTZ GROWTH WITH RESECTION (alpha, K, t_resection parametrization)
// =============================================================================

double growth_gompertz_alpha_K_resection(double x, const arma::vec& param,
                                         double birth_time, double t_diag);

double time_gompertz_alpha_K_resection(double x, const arma::vec& param,
                                       double birth_time, double t_diag);

// =============================================================================
// GOMPERTZ GROWTH WITH PARTIAL RESECTION
// =============================================================================

double growth_gompertz_alpha_K_partial_resection(double x, const arma::vec& param,
                                                 double birth_time, double t_diag);

double time_gompertz_alpha_K_partial_resection(double x, const arma::vec& param,
                                               double birth_time, double t_diag);

// =============================================================================
// GOMPERTZ GROWTH WITH A PAUSE (alpha, K, pause_start, pause_end)
// =============================================================================

double growth_gompertz_alpha_K_pause(double x, const arma::vec& param,
                                     double birth_time, double t_diag);

double time_gompertz_alpha_K_pause(double x, const arma::vec& param,
                                   double birth_time, double t_diag);

} // namespace metamats

#endif
