#ifndef METAMATS_FUNCTION_SPEC_H
#define METAMATS_FUNCTION_SPEC_H

#include "common.h"

namespace metamats {

// Name of the R package registering the C functions. It was "metamats"
// before the package was renamed: models saved then (e.g. in .RData files)
// still name it, so that name is read as the current one.
inline std::string canonical_package(const std::string& pkg) {
    return pkg == "metamats" ? "metamatsindiv" : pkg;
}

/**
 * @struct FunctionSpec
 * @brief Specification for a callable function (R or C++)
 *
 * Encapsulates the information needed to resolve a function:
 * - symbol: the function name
 * - package: the package containing the function
 * - is_c: whether this is a C++ function (true) or R function (false)
 *
 * This struct enables clean parameter passing from R to C++ with
 * automatic type conversion via Rcpp::as<>.
 */
struct FunctionSpec {
    std::string symbol;
    std::string package;
    bool is_c;

    FunctionSpec() : symbol(""), package(""), is_c(false) {}

    FunctionSpec(const std::string& sym, const std::string& pkg, bool c)
        : symbol(sym), package(canonical_package(pkg)), is_c(c) {}
};

} // namespace metamats

// Rcpp::as<> specialization for automatic R list -> FunctionSpec conversion
// Enables: FunctionSpec spec = Rcpp::as<metamats::FunctionSpec>(r_list);
namespace Rcpp {
    template<> inline metamats::FunctionSpec as(SEXP x) {
        Rcpp::List info(x);
        return metamats::FunctionSpec(
            as<std::string>(info["symbol"]),
            as<std::string>(info["package"]),
            as<bool>(info["is_c"])
        );
    }
}

#endif // METAMATS_FUNCTION_SPEC_H
