#ifndef METAMATS_RESECTION_SPEC_H
#define METAMATS_RESECTION_SPEC_H

#include "common.h"

namespace metamats {

/**
 * @enum ResectionType
 * @brief Type of tumor resection
 */
enum class ResectionType {
    COMPLETE = 1,  // Complete resection: size = 0 after t_resection
    PARTIAL = 2    // Partial resection: size reduced by remaining_fraction
};

/**
 * @struct ResectionSpec
 * @brief Specification for tumor resection behavior
 *
 * Defines how resection is applied to a growth model:
 * - type: COMPLETE or PARTIAL
 * - t_resection_idx: parameter index for resection time
 * - remaining_fraction_idx: parameter index for remaining fraction (PARTIAL only)
 */
struct ResectionSpec {
    ResectionType type;
    int t_resection_idx;
    int remaining_fraction_idx;  // Only used for PARTIAL, -1 otherwise

    ResectionSpec()
        : type(ResectionType::COMPLETE), t_resection_idx(0), remaining_fraction_idx(-1) {}

    ResectionSpec(ResectionType t, int t_res_idx, int frac_idx = -1)
        : type(t), t_resection_idx(t_res_idx), remaining_fraction_idx(frac_idx) {}
};

} // namespace metamats

// Rcpp::as<> specialization for automatic R list -> ResectionSpec conversion
namespace Rcpp {
    template<> inline metamats::ResectionSpec as(SEXP x) {
        Rcpp::List info(x);
        int type_int = as<int>(info["type"]);
        metamats::ResectionType type = static_cast<metamats::ResectionType>(type_int);
        int t_resection_idx = as<int>(info["t_resection_idx"]);

        int remaining_fraction_idx = -1;
        if (info.containsElementNamed("remaining_fraction_idx")) {
            SEXP frac_sexp = info["remaining_fraction_idx"];
            if (!Rf_isNull(frac_sexp) && !ISNA(INTEGER(frac_sexp)[0])) {
                remaining_fraction_idx = as<int>(frac_sexp);
            }
        }

        return metamats::ResectionSpec(type, t_resection_idx, remaining_fraction_idx);
    }
}

#endif // METAMATS_RESECTION_SPEC_H
