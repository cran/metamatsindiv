#ifndef METAMATS_DORMANCY_SPEC_H
#define METAMATS_DORMANCY_SPEC_H

#include "common.h"

namespace metamats {

/**
 * @struct DormancySpec
 * @brief Specification for dormancy behavior
 *
 * Dormancy introduces a delay before growth begins. The tumor remains
 * at initial size during the dormancy period tau before normal growth resumes.
 */
struct DormancySpec {
    int tau_idx;  ///< Index of dormancy duration parameter in param vector (1-based R index)

    DormancySpec() : tau_idx(-1) {}
    DormancySpec(int tau) : tau_idx(tau) {}
};

} // namespace metamats

// Rcpp::as<> specialization for DormancySpec
namespace Rcpp {

template<>
inline metamats::DormancySpec as(SEXP sexp) {
    Rcpp::List spec_list(sexp);

    int tau_idx = Rcpp::as<int>(spec_list["tau_idx"]);

    return metamats::DormancySpec(tau_idx);
}

} // namespace Rcpp

#endif // METAMATS_DORMANCY_SPEC_H
