#' DissFunction
#'
#' Creates an Object of class DissFunction. This class represents a
#' dissemination Submodel.
#'
#' @param name \[character\] Name of the dissemination model
#' @param parameters [ParameterObject] Parameters of the submodel
#' @param f [ModelFunction] The dissemination function: `d(V) = f(V, param)`
#'
#' @return [DissFunction] A newly constructed DissFunction object (extends SubModel)
#'   containing:
#'   - `name`: human readable name
#'   - `parameters`: ParameterObject with parameter metadata
#'   - `f`: ModelFunction for dissemination rate computation
#'
#' @details
#' DissFunction represents the dissemination (metastatic seeding) component
#' of a tumor model. The dissemination function computes the instantaneous
#' rate at which new metastases are seeded as a function of primary tumor
#' size and model parameters.
#'
#' **Mathematical Definition:**
#'
#' The dissemination rate `d(V)` represents the expected number of new
#' metastases per unit time when the primary tumor has size V. The cumulative
#' number of metastases up to time t is:
#'
#' ```
#' N(t) = integral_0^t d(V(s)) ds
#' ```
#'
#' where `V(s)` is the primary tumor size at time s (from GrowthPT).
#'
#' **Common Dissemination Models:**
#'
#' Pre-built dissemination models are available in the metamatsindiv package:
#' - `DissModel_Constant()`: constant rate `d(V) = mu`
#' - `DissModel_Simple()`: proportional rate `d(V) = mu * V`
#' - `DissModel_Gamma()`: power-law rate `d(V) = mu * V^gamma`
#'
#' The proportional model (`d = mu * V`) is biologically motivated: larger
#' tumors have more cells that can potentially metastasize.
#'
#' @seealso [SubModel] for the base class,
#'   [GrowthPT] for primary tumor growth (provides V(t)),
#'   [ModelObject] for the complete model,
#'   [meta_birth_times()] for computing metastasis birth times from dissemination
#'
#' @examples
#' # Use a pre-built dissemination model (mu at index 3)
#' diss_model <- DissModel_Simple(idx = 3)
#'
#' # Or build one: d(V) = mu * V^gamma, with mu and gamma at indices 3 and 4
#' params <- ParameterObject(
#'   names = c("mu", "gamma"),
#'   idx = c(3, 4),
#'   type = c("owned", "owned"),
#'   status = c("optim.log", "optim")
#' )
#' diss_f <- ModelFunction(
#'   name = "Power-law dissemination",
#'   parameters_number = 2L,
#'   result_dim = 1L,
#'   extra_args = FALSE,
#'   f = FunctionImpl(symbol = "diss_gamma", package = "metamatsindiv", type = "C")
#' )
#' diss <- DissFunction(name = "Power-law dissemination", parameters = params, f = diss_f)
#' diss
#'
#' @export
DissFunction <- function(name, parameters, f) {
  # name and parameters are checked by SubModel
  .check_arg(f, "ModelFunction")

  self <- SubModel(name, parameters)

  if (f$parameters_number != self$parameters$number){
    stop_model_incompatible_param_count(f$parameters_number, self$parameters$number, "dissemination function")
  }

  self$f <- f
  class(self) <- c("DissFunction", class(self))

  return(self)
}

#' @export
toString.DissFunction <- function(x, ...) {
  as.character(glue::glue("<DissFunction> '{x$name}' ({x$parameters$number} parameters)"))
}

#' @export
print.DissFunction <- function(x, ...) {
  cat(toString(x))
  cat("\n")
  cat("  Dissemination function: ", x$f$name, "\n")
  cat("  Parameters: ", toString(x$parameters), "\n")
  invisible(x)
}

# Internal helpers for DissFunction

#' Get dissemination function from DissFunction
#'
#' Get the dissemination rate function from a DissFunction
#'
#' Returns the [ModelFunction] that encapsulates the dissemination rate
#' (i.e., the rate at which metastases are seeded from the primary tumor).
#' Used by external backends (e.g., population SAEM fitting) to obtain the
#' C function pointer and metadata needed to drive metastasis simulation.
#'
#' @param self [DissFunction] A dissemination submodel
#'
#' @return [ModelFunction] Dissemination rate function with symbol, package,
#'   and C/R type information accessible via [.get_function_info()]
#'
#' @seealso [.get_growth_f()], [.get_function_info()]
#'
#' @keywords internal
#' @export
.get_diss_f <- function(self) {
  UseMethod(".get_diss_f")
}

#' @rdname dot-get_diss_f
#' @export
.get_diss_f.DissFunction <- function(self) {
  self$f
}