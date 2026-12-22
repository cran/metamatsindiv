// Dissemination model functions for metamats
// Native scalar implementations.

#include <cmath>
#include "models-dissemination.h"

namespace metamats {

// =============================================================================
// PROPORTIONAL DISSEMINATION
// =============================================================================
// d(V) = mu * V

double diss_proportional(double x, const arma::vec& param,
                         double /*birth_time*/, double /*t_diag*/) {
    return x * param[0];
}


// =============================================================================
// POWER-LAW DISSEMINATION
// =============================================================================
// d(V) = mu * V^gamma, and 0 for an empty (resected) tumor: pow(0, gamma)
// would give mu for gamma = 0 and +Inf for gamma < 0.

double diss_gamma(double x, const arma::vec& param,
                  double /*birth_time*/, double /*t_diag*/) {
    double mu    = param[0];
    double gamma = param[1];
    if (x <= 0.0) return 0.0;
    return mu * std::pow(x, gamma);
}

} // namespace metamats
