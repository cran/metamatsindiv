#' ModelFunction
#'
#' Creates an Object of class ModelFunction. This class represents a function
#' used by the model. All functions used by the model must have the following
#' signature: `f(x, param, birth_time, t_diag) -> numeric`
#'
#' @param name \[character\] Human readable name of the function
#' @param parameters_number \[integer\] Length of the parameter argument
#'   expected by the function
#' @param result_dim \[integer\] Dimension of the function's output
#' @param extra_args \[logical\] Placeholder for future ODE-style extensions.
#'   **Note:** `extra_args = TRUE` is scaffolding for future ODE support and is
#'   not yet implemented. Functions with `extra_args = TRUE` will cause
#'   `unimplemented()` errors at runtime. Use `supports_direct_integration()` on
#'   a ModelObject to check if the model uses only analytical components.
#' @param f [FunctionImpl] The implementation of the function (R or C++)
#' @param vectorized \[logical\] Is the function vectorized over x. Defaults to
#'   `!extra_args` (non-extra_args functions are typically vectorized)
#'
#' @return [ModelFunction] A newly constructed ModelFunction object containing:
#'   - `name`: human readable function name
#'   - `parameters_number`: expected parameter vector length
#'   - `result_dim`: output dimension
#'   - `extra_args`: placeholder flag for future ODE extensions
#'   - `vectorized`: whether function handles vector x
#'   - `f`: the underlying FunctionImpl
#'
#' @details
#' ModelFunction wraps a [FunctionImpl] and adds metadata about expected inputs
#' and outputs. It handles vectorization automatically: if a function is not
#' vectorized, ModelFunction will apply it element-wise when given a vector input.
#'
#' **Function signature requirements:**
#'
#' All model functions must accept four arguments:
#' - `x` \[numeric\]: the independent variable (time for growth, size for dissemination)
#' - `param` \[numeric\]: parameter vector of length `parameters_number`
#' - `birth_time` \[numeric\]: birth time (for clinical time computation)
#' - `t_diag` \[numeric\]: diagnosis time (for clinical time computation)
#'
#' **Vectorization:**
#'
#' When `vectorized = TRUE`, the function is called once with the full x vector.
#' When `vectorized = FALSE`, the function is called separately for each element
#' of x using `sapply()`.
#'
#' @seealso [FunctionImpl] for the underlying function implementation,
#'   [.call()] for invoking the function
#'
#' @examples
#' # Create a ModelFunction wrapping a C++ implementation
#' impl <- FunctionImpl(
#'   symbol = "growth_gompertz_alpha_K",
#'   package = "metamatsindiv",
#'   type = "C"
#' )
#'
#' mf <- ModelFunction(
#'   name = "Gompertz Growth",
#'   parameters_number = 2L,
#'   result_dim = 1L,
#'   extra_args = FALSE,
#'   f = impl
#' )
#' mf
#'
#' @export
ModelFunction <- function(name, parameters_number, result_dim, extra_args, f, vectorized = !extra_args) {

  .check_arg(name, "character")
  .validate  (name, .validate_length)

  .check_arg(parameters_number, "integer")
  .validate  (parameters_number, .validate_length)

  .check_arg(result_dim, "integer")
  .validate  (result_dim, .validate_length)

  .check_arg(extra_args, "logical")
  .validate  (extra_args, .validate_length)

  .check_arg(f, "FunctionImpl")

  self <- list(
    name = name,
    parameters_number = parameters_number,
    result_dim = result_dim,
    extra_args = extra_args,
    vectorized = vectorized,
    f = f
  )
  class(self) <- "ModelFunction"
  return(self)
}

#' @export
toString.ModelFunction <- function(x, ...) {
  as.character(glue(
    "<ModelFunction> '{x$name}' ({x$parameters_number} parameters -> {x$result_dim})"
  ))
}

#' @export
print.ModelFunction <- function(x, ...) {
  cat(toString(x))
  cat("\n")

  invisible(x)
}

#' @rdname dot-call
#' @export
.call.ModelFunction <- function(self, x, param, birth_time = NA, t_diag = NA, ...) {
  if (self$vectorized || length(x) == 1){
    .call(self$f, x, param, birth_time, t_diag)
  } else {
    sapply(x, .call, self = self$f, param = param, birth_time = birth_time, t_diag = t_diag)
  }
}

# Internal helpers for ModelFunction

#' Extract backend specification from a ModelFunction
#'
#' Returns the fields needed by C++ backends to identify and call the underlying function: the symbol name, the package it lives in, whether it is a compiled C function or an R function, and an external pointer to the resolved implementation.
#'
#' This is the primary bridge between the R model representation and any
#' external C++ fitting backend (e.g., the SAEM population estimator in
#' metamatspop).
#'
#' @param self [ModelFunction] A model function object obtained from
#'   [.get_growth_f()], [.get_time_f()], or [.get_diss_f()]
#'
#' @return \[list\] with fields:
#'   - `symbol` \[character\]: name of the underlying function
#'   - `package` \[character\]: package exporting the function (`""` for R closures)
#'   - `is_c` \[logical\]: `TRUE` if the function is a compiled C symbol
#'   - `xptr` \[externalptr\]: external pointer to the resolved C++ FunctionImpl (or a resection/dormancy wrapper). Callers that evaluate the function must use `xptr`: wrappers have no registered C symbol to look up by name.
#'
#' @seealso [.get_growth_f()], [.get_time_f()], [.get_diss_f()]
#'
#' @keywords internal
#' @export
.get_function_info <- function(self) {
  UseMethod(".get_function_info")
}

#' @rdname dot-get_function_info
#' @export
.get_function_info.ModelFunction <- function(self) {
  list(
    symbol = self$f$symbol,
    package = self$f$package,
    is_c = self$f$type == FUNC_TYPE_C,
    xptr = self$f$.xptr
  )
}

#' Check if function uses extra arguments
#'
#' Returns whether the function requires PT/meta state arguments.
#'
#' @param self [ModelFunction] The model function
#' @return \[logical\] TRUE if function uses extra arguments
#' @keywords internal
.has_extra_args <- function(self) {
  UseMethod(".has_extra_args")
}

#' @keywords internal
.has_extra_args.ModelFunction <- function(self) {
  self$extra_args
}
