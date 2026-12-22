// Dissemination model functions for metamats

#ifndef MODELS_DISSEMINATION_H
#define MODELS_DISSEMINATION_H

#include "common.h"

namespace metamats {

// Proportional dissemination: d(V) = mu * V
double diss_proportional(double x, const arma::vec& param,
                         double birth_time, double t_diag);

// Power-law dissemination: d(V) = mu * V^gamma
double diss_gamma(double x, const arma::vec& param,
                  double birth_time, double t_diag);

} // namespace metamats

#endif
