#' GrowthSubModel
#'
#' Creates an Object of class GrowthSubModel. This class represents
#' the common part for PT and metastases growth submodel.
#'
#' @param name \[character\] Name of the submodel
#' @param parameters [ParameterObject] Parameters info of the submodel
#' @param growth_f [ModelFunction] Function to compute the size of a tumor
#'   given the time: `V(t) = growth_f(t, param)`
#' @param time_f [ModelFunction] Function to compute the time needed to reach
#'   a certain size: `t(V) = time_f(V, param)` (inverse of growth_f)
#' @param ode \[logical\] Are the model functions ODE definitions?
#'   **Note:** ODE support is scaffolding for future development and is not yet
#'   implemented. Setting `ode = TRUE` will cause `unimplemented()` errors at
#'   runtime. Use `supports_direct_integration()` on a ModelObject to check if
#'   the model uses only analytical (non-ODE) components.
#'
#' @return [GrowthSubModel] A newly constructed GrowthSubModel object containing:
#'   - `name`: human readable name
#'   - `parameters`: ParameterObject with parameter metadata
#'   - `growth_f`: forward growth function (time -> size)
#'   - `time_f`: inverse growth function (size -> time)
#'   - `ode`: ODE flag (placeholder for future ODE support)
#'
#' @details
#' GrowthSubModel is the base class for all growth models in the metamatsindiv framework.
#' It encapsulates both a forward function (size at time t) and an inverse function
#' (time to reach size V). Both functions are required because different algorithms
#' need different directions:
#' - Simulation uses growth_f: given birth time, compute size at observation
#' - Fitting sometimes uses time_f: given observed size, compute birth time
#'
#' **Mathematical Requirements:**
#'
#' The growth function must satisfy:
#' - `growth_f(0, param) = 1` (initial size of 1 cell)
#' - `growth_f(t, param)` is monotonically increasing in t
#' - `time_f(growth_f(t, param), param) = t` (inverse relationship)
#'
#' **Creating Custom Growth Models:**
#'
#' A growth law of your own needs no change to the package. To create one (see `vignette("custom-growth-law")` for a worked example):
#' 1. Define growth_f implementing `V(t) = f(t, param)`, as an R function `function(x, param, birth_time = NA, t_diag = NA)` vectorised in `x`, where `param` holds the submodel's parameters in the order of its ParameterObject
#' 2. Define time_f implementing `t(V) = f^{-1}(V, param)`, with the same signature
#' 3. Create ParameterObject with parameter names and indices
#' 4. Wrap each function with [FunctionImpl()] (`package = ""` for a function of the global environment) and [ModelFunction()], then with GrowthSubModel, and convert to GrowthPT or GrowthMeta
#' 5. Before an individual fit, set the bounds of the optimised parameters with [set_param_bounds()]: they are `[-Inf, Inf]` by default, and a log-scale parameter (`"optim.log"`) needs bounds >= 0
#'
#' The model then works with every function of the package (simulation, fits, the [with_resection()] and [with_dormancy()] wrappers) and with the population fits of **metamatspop**, except that **metamatspop** does not support the [with_resection()] and [with_dormancy()] wrappers yet, whatever the growth law. A growth law in R is called from C++ once per evaluation, so it is slower than the built-in laws; for speed, write it in C++ in your own package (see [FunctionImpl()]).
#'
#' Pre-built growth models are available in the metamatsindiv package:
#' - `Growth_Exponential()` for exponential growth
#' - `Growth_Gompertz_alpha_K()` for Gompertz growth
#' - `Growth_Logistic()` for logistic growth
#'
#' @seealso [GrowthPT] for primary tumor growth wrapper,
#'   [GrowthMeta] for metastasis growth wrapper,
#'   [SubModel] for the base class,
#'   [growth()] for calling the growth function,
#'   [time_to_growth()] for calling the inverse function
#'
#' @examples
#' # Exponential growth from one cell, V(t) = exp(a t), written in R
#' growth_exp <- function(x, param, birth_time = NA, t_diag = NA) exp(param[1] * x)
#' time_exp <- function(x, param, birth_time = NA, t_diag = NA) log(x) / param[1]
#'
#' growth_model <- GrowthSubModel(
#'   name = "Exponential growth from one cell",
#'   parameters = ParameterObject(names = "a", idx = 1, type = "owned", status = "optim"),
#'   growth_f = ModelFunction("V(t)", 1L, 1L, FALSE, FunctionImpl("growth_exp", "", "R")),
#'   time_f = ModelFunction("t(V)", 1L, 1L, FALSE, FunctionImpl("time_exp", "", "R"))
#' )
#' growth_model
#' growth(growth_model, c(0, 100, 200), param = 0.05)
#'
#' # Use it for the primary tumor
#' as.GrowthPT(growth_model)
#'
#' @export
GrowthSubModel <- function(name, parameters, growth_f, time_f, ode = FALSE) {
  .check_arg(growth_f, "ModelFunction")
  .check_arg(time_f, "ModelFunction")
  .check_arg(ode, "logical")
  .validate(ode, .validate_length)

  self <- SubModel(name, parameters)

  if (growth_f$parameters_number != self$parameters$number){
    stop_model_incompatible_param_count(growth_f$parameters_number, self$parameters$number, "growth function")
  }

  if (time_f$parameters_number != self$parameters$number){
    stop_model_incompatible_param_count(time_f$parameters_number, self$parameters$number, "time function")
  }

  if (!ode & (growth_f$extra_args | time_f$extra_args))  {
    stop_model_direct_extra_args()
  }
  self$growth_f <- growth_f
  self$time_f <- time_f
  self$ode <- ode

  class(self) <- c("GrowthSubModel", class(self))
  return(self)
}

#' @export
growth.GrowthSubModel <- function(self, x, birth_time = NA, t_diag = NA, param, ...) {
  .check_arg(x, "numeric")
  .check_arg(param, "numeric")

  if (self$ode)
    unimplemented("growth function for ode")
  .call(self$growth_f, x, param, birth_time, t_diag)
}

#' @export
time_to_growth.GrowthSubModel <- function(self, x, birth_time = NA, t_diag = NA, param, ...) {
  .check_arg(x, "numeric")
  .check_arg(param, "numeric")

  if (self$ode)
    unimplemented("time to growth function for ode")
  .call(self$time_f, x, param, birth_time, t_diag)
}

#' @export
toString.GrowthSubModel <- function(x, ...) {
  as.character(glue::glue("<GrowthSubModel> '{x$name}' ({x$parameters$number} parameters)"))
}

#' @export
print.GrowthSubModel <- function(x, ...) {
  cat(toString(x))
  cat("\n")
  cat("  Growth function: ", x$growth_f$name, "\n")
  cat("  Parameters: ", toString(x$parameters), "\n")
  invisible(x)
}

# Internal helpers for GrowthSubModel

#' Get the growth function from a GrowthSubModel
#'
#' Returns the [ModelFunction] that computes the tumor size V(t) for this submodel. Used by external backends (e.g., population SAEM fitting) to obtain the C function pointer and metadata.
#'
#' @param self [GrowthSubModel] A GrowthPT or GrowthMeta submodel
#'
#' @return [ModelFunction] Growth function with symbol, package, and
#'   C/R type information accessible via [.get_function_info()]
#'
#' @seealso [.get_time_f()], [.get_function_info()]
#'
#' @keywords internal
#' @export
.get_growth_f <- function(self) {
  UseMethod(".get_growth_f")
}

#' @rdname dot-get_growth_f
#' @export
.get_growth_f.GrowthSubModel <- function(self) {
  self$growth_f
}

#' Get the time-to-volume function from a GrowthSubModel
#'
#' Returns the [ModelFunction] that computes the time required to reach a
#' given volume (the inverse of the growth function). Used by external backends, e.g. to compute the time to recurrence.
#'
#' @param self [GrowthSubModel] A GrowthPT or GrowthMeta submodel
#'
#' @return [ModelFunction] Time-to-volume function with symbol, package, and
#'   C/R type information accessible via [.get_function_info()]
#'
#' @seealso [.get_growth_f()], [.get_function_info()]
#'
#' @keywords internal
#' @export
.get_time_f <- function(self) {
  UseMethod(".get_time_f")
}

#' @rdname dot-get_time_f
#' @export
.get_time_f.GrowthSubModel <- function(self) {
  self$time_f
}

#' Check if model is ODE-based
#'
#' @param self [GrowthSubModel] The growth submodel
#' @return \[logical\] TRUE if model uses ODE
#' @keywords internal
.is_ode <- function(self) {
  UseMethod(".is_ode")
}

#' @keywords internal
.is_ode.GrowthSubModel <- function(self) {
  self$ode
}

#' @export
get_parameters.GrowthSubModel <- function(self, ...) {
  self$parameters
}

#' @export
get_param_idx.GrowthSubModel <- function(self) {
  params <- get_parameters(self)
  get_param_idx(params)
}

