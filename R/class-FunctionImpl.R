#' Function Implementation Type Constants
#'
#' Constants defining function implementation types for use in [FunctionImpl].
#'
#' @details
#' - `FUNC_TYPE_R`: Function is implemented in R
#' - `FUNC_TYPE_C`: Function is implemented in C++ (via Rcpp)
#' - `FUNC_TYPES`: Vector of all valid function types for validation
#'
#' @seealso [FunctionImpl]
#'
#' @examples
#' FUNC_TYPES
#' FunctionImpl("growth_gompertz_alpha_K", "metamatsindiv", FUNC_TYPE_C)
#'
#' @name func-type-constants
#' @rdname func-type-constants
NULL

#' @rdname func-type-constants
#' @export
FUNC_TYPE_R <- "R"

#' @rdname func-type-constants
#' @export
FUNC_TYPE_C <- "C"

#' @rdname func-type-constants
#' @export
FUNC_TYPES <- c(FUNC_TYPE_R, FUNC_TYPE_C)

#' FunctionImpl
#'
#' Creates an Object of class FunctionImpl. This class represents a link to an
#' R or C++ implementation of a model function.
#'
#' @param symbol [character] Internal name of the function (e.g., "growth_gompertz_alpha_K")
#' @param package [character] Package name where the function is defined.
#'   Use empty string "" for functions in the global environment.
#' @param type [character] Either "R" for R functions or "C" for C++ functions
#'
#' @return [FunctionImpl] A newly constructed FunctionImpl object containing:
#'   - `symbol`: the function name
#'   - `package`: the package name
#'   - `type`: "R" or "C"
#'   - `ptr`: a callable function wrapper
#'   - `.xptr`: external pointer to C++ FunctionImpl object
#'
#' @details
#' FunctionImpl provides a unified interface to call either R or C++ functions
#' with the standard model function signature: `f(x, param, birth_time, t_diag)`.
#'
#' Both R and C++ functions are backed by a C++ FunctionImpl class that caches
#' function lookups for performance. Resolution happens eagerly at construction.
#'
#' All model functions must follow the signature:
#' ```
#' function(x, param, birth_time = NA, t_diag = NA) -> numeric
#' ```
#'
#' **Where the function is looked up.** With `type = "R"` and `package = ""`, the function is looked up by name in the global environment, once, when the FunctionImpl is created: define it at the top level of your script (a function defined inside another function is not found), and recreate the model after redefining it. With a package name, it is looked up in that package's namespace.
#'
#' **C++ functions.** With `type = "C"`, the function is a C++ function `double f(double x, const arma::vec& param, double birth_time, double t_diag)` that `package` registers with `R_RegisterCCallable(package, symbol, ...)` (see `src/export_to_R.cpp` of metamatsindiv). It runs at the speed of the built-in laws, whereas an R function is called from C++ once per evaluation.
#'
#' @seealso [ModelFunction] for the wrapper that adds execution metadata,
#'   [.call()] for invoking the function
#'
#' @examples
#' # R function implementation (Gompertz growth, parameters alpha and K)
#' my_growth <- function(x, param, birth_time = NA, t_diag = NA) {
#'   exp(log(param[2]) * (1 - exp(-param[1] * x / log(param[2]))))
#' }
#'
#' # Create FunctionImpl for R function (package "": a function of the global environment)
#' impl_r <- FunctionImpl(symbol = "my_growth", package = "", type = "R")
#' impl_r
#'
#' # Create FunctionImpl for C function from metamatsindiv
#' impl_c <- FunctionImpl(
#'   symbol = "growth_gompertz_alpha_K",
#'   package = "metamatsindiv",
#'   type = "C"
#' )
#'
#' @export
FunctionImpl <- function(symbol, package, type) {
  .check_arg(symbol, "character")
  .check_arg(package, "character")
  .check_arg(type, "character")
  .validate(type, .validate_values, values = FUNC_TYPES)

  is_c <- (type == FUNC_TYPE_C)

  # Create C++ FunctionImpl and validate
  xptr <- cpp_FunctionImpl_create(symbol, package, is_c)
  if (!cpp_FunctionImpl_validate(xptr)) {
    stop_invalid_function(symbol, package, type)
  }

  # Unified wrapper - all calls go through C++
  ptr <- function(x, param, birth_time = NA, t_diag = NA) {
    cpp_FunctionImpl_call(xptr, x, param, birth_time, t_diag)
  }

  self <- list(
    symbol = symbol,
    package = package,
    type = type,
    ptr = ptr,
    .xptr = xptr
  )

  class(self) <- "FunctionImpl"
  return(self)
}

#' Verify that a C++ function exists
#'
#' Checks whether a C++ function with the given symbol is exported from the
#' specified package.
#'
#' @param symbol \[character\] Name of the C++ function
#' @param package \[character\] Name of the package exporting the function
#'
#' @return \[logical\] TRUE if the function exists, FALSE otherwise
#'
#' @keywords internal
check_exported_function <- function(symbol, package) {
  if(is(try(cpp_check_exported_function(symbol, package), silent = TRUE), "try-error")) FALSE else TRUE
}

#' @export
toString.FunctionImpl <- function(x, ...) {
  as.character(glue("<FunctionImpl> {x$type}: `{x$symbol}`"))
}

#' @export
print.FunctionImpl <- function(x, ...) {
  cat(toString(x))
  cat("\n")
  invisible(x)
}

#' @rdname dot-call
#' @keywords internal
#' @export
.call.FunctionImpl <- function(self, x, param, birth_time = NA, t_diag = NA, ...) {
  self$ptr(x, param, birth_time, t_diag)
}


#' FunctionImpl_Resection
#'
#' Subclass of FunctionImpl that wraps a base growth/time function with resection logic.
#' This enables applying resection to any growth model without duplicating code.
#'
#' @param base_growth_impl [FunctionImpl] Base growth FunctionImpl to wrap. Kept
#'   as a live reference (not just its `.xptr`) so it isn't garbage-collected
#'   out from under the composed C++ object, which only holds a raw pointer to it.
#' @param base_time_impl [FunctionImpl] Base time FunctionImpl to wrap. Same
#'   lifetime note as `base_growth_impl`.
#' @param resection_spec [list] Resection specification with type, t_resection_idx,
#'   and optionally remaining_fraction_idx
#' @param is_growth [logical] TRUE to create growth wrapper, FALSE for time wrapper
#'
#' @return [FunctionImpl_Resection] A FunctionImpl subclass with resection behavior
#'
#' @details
#' FunctionImpl_Resection wraps base growth and time functions with resection logic:
#' - For complete resection: size = 0 after t_resection
#' - For partial resection: size reduced by remaining_fraction after t_resection
#'
#' The wrapper IS-A FunctionImpl, so it works everywhere FunctionImpl is expected.
#' This enables composition (stacking multiple wrappers).
#'
#' @seealso [with_resection()] for the user-facing API
#'
#' @keywords internal
#' @export
FunctionImpl_Resection <- function(base_growth_impl, base_time_impl, resection_spec, is_growth = TRUE) {
  # Create ResectionFunctionImpl, returned as XPtr<FunctionImpl> for composition
  xptr <- cpp_ResectionFunctionImpl_create(base_growth_impl$.xptr, base_time_impl$.xptr, resection_spec, is_growth)

  # Use standard FunctionImpl call since ResectionFunctionImpl inherits from FunctionImpl
  ptr <- function(x, param, birth_time = NA, t_diag = NA) {
    cpp_FunctionImpl_call(xptr, x, param, birth_time, t_diag)
  }

  self <- list(
    symbol = "resection_wrapper",
    package = "metamatsindiv",
    type = "C",
    ptr = ptr,
    .xptr = xptr,
    .base_growth = base_growth_impl,
    .base_time = base_time_impl
  )

  class(self) <- c("FunctionImpl_Resection", "FunctionImpl")
  return(self)
}


#' FunctionImpl_Dormancy
#'
#' Subclass of FunctionImpl that wraps a base growth/time function with dormancy logic.
#' This enables applying dormancy to any growth model without duplicating code.
#'
#' @param base_growth_impl [FunctionImpl] Base growth FunctionImpl to wrap. Kept
#'   as a live reference (not just its `.xptr`) so it isn't garbage-collected
#'   out from under the composed C++ object, which only holds a raw pointer to it.
#' @param base_time_impl [FunctionImpl] Base time FunctionImpl to wrap. Same
#'   lifetime note as `base_growth_impl`.
#' @param dormancy_spec [list] Dormancy specification with tau_idx
#' @param is_growth [logical] TRUE to create growth wrapper, FALSE for time wrapper
#'
#' @return [FunctionImpl_Dormancy] A FunctionImpl subclass with dormancy behavior
#'
#' @details
#' FunctionImpl_Dormancy wraps base growth and time functions with dormancy logic:
#' - Growth: returns base_growth(x - tau), shifting age by dormancy period
#' - Time: returns base_time(x) + tau, adding dormancy period to result
#'
#' The wrapper IS-A FunctionImpl, so it works everywhere FunctionImpl is expected.
#' This enables composition (stacking multiple wrappers).
#'
#' @seealso [with_dormancy()] for the user-facing API
#'
#' @keywords internal
#' @export
FunctionImpl_Dormancy <- function(base_growth_impl, base_time_impl, dormancy_spec, is_growth = TRUE) {
  # Create DormancyFunctionImpl, returned as XPtr<FunctionImpl> for composition
  xptr <- cpp_DormancyFunctionImpl_create(base_growth_impl$.xptr, base_time_impl$.xptr, dormancy_spec, is_growth)

  # Use standard FunctionImpl call since DormancyFunctionImpl inherits from FunctionImpl
  ptr <- function(x, param, birth_time = NA, t_diag = NA) {
    cpp_FunctionImpl_call(xptr, x, param, birth_time, t_diag)
  }

  self <- list(
    symbol = "dormancy_wrapper",
    package = "metamatsindiv",
    type = "C",
    ptr = ptr,
    .xptr = xptr,
    .base_growth = base_growth_impl,
    .base_time = base_time_impl
  )

  class(self) <- c("FunctionImpl_Dormancy", "FunctionImpl")
  return(self)
}