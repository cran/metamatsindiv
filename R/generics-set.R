# Set parameters ---------
#' Set model parameter values
#'
#' Sets new values for model parameters by name.
#'
#' @param self [ModelObject] Model object
#' @param ... Named parameter values to set
#'
#' @return The updated object with new parameter values
#'
#' @seealso [get_param_optim()], [set_param_optim()], [set_param_bounds()]
#'
#' @examples
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12)
#' model <- set_param(model, pt = c(alpha = 0.005), dissemination = c(mu = 1e-10))
#' get_param_value(model, "alpha")
#'
#' @export
set_param <- function(self, ...) {
  UseMethod("set_param", self)
}


#' Set parameters to optimize
#'
#' Configures which parameters should be optimized and their optimization status.
#'
#' @param self [ModelObject] or [SubModel] object
#' @param ... Arguments specifying parameter optimization settings
#'
#' @return The updated object with new optimization configuration
#'
#' @seealso [set_param()], [get_idx_optim()]
#'
#' @examples
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12)
#' # Optimize alpha on the log scale and keep mu fixed
#' model <- set_param_optim(
#'   model,
#'   pt = c(alpha = PARAM_STATUS_OPTIM_LOG),
#'   dissemination = c(mu = PARAM_STATUS_FIXED)
#' )
#' get_param_status(get_parameters(get_pt_model(model)))
#'
#' @export
set_param_optim <- function(self, ...) {
  UseMethod("set_param_optim", self)
}

#' Set parameter indexes
#'
#' Replaces the parameter indices in a model object.
#'
#' @param self [SubModel] or similar object
#' @param idx [integer] New vector of parameter indices
#' @param ... Additional parameters for methods
#'
#' @return The updated object with new indices
#'
#' @seealso [get_param_idx()]
#'
#' @keywords internal
#' @export
set_param_idx <- function(self, idx, ...) {
  UseMethod("set_param_idx", self)
}

#' Set parameter vector (internal)
#'
#' Internal method to set the raw parameter vector. End users should use
#' [set_param()] instead.
#'
#' @param self [ModelObject] Model object
#' @param param [numeric] New parameter vector
#' @param ... Arguments passed down to methods
#'
#' @return The updated object
#'
#' @seealso [set_param()] for user-friendly parameter setting
#'
#' @keywords internal
#' @export
.set_param_value <- function(self, param, ...) {
  UseMethod(".set_param_value", self)
}

#' Set optimized parameters (internal)
#'
#' Internal method to set optimized parameter values. End users should use
#' [set_param()] instead.
#'
#' @param self [ModelObject] Model object
#' @param param [numeric] New parameter vector for optimized parameters
#' @param ... Arguments passed down to methods
#'
#' @return The updated object
#'
#' @rdname dot-set_param_optim_value
#' @seealso [set_param()] for user-friendly parameter setting
#'
#' @keywords internal
#' @export
.set_param_optim_value <- function(self, param, ...) {
  UseMethod(".set_param_optim_value", self)
}

#' Set parameter bounds
#'
#' Sets lower and upper bounds for parameter optimization.
#'
#' @param self [ModelObject] or [SubModel] object
#' @param pt \[list\] Bounds for primary tumor parameters (for ModelObject)
#' @param meta \[list\] Bounds for metastasis parameters (for ModelObject)
#' @param dissemination \[list\] Bounds for dissemination parameters (for ModelObject)
#' @param ... Named arguments specifying bounds for each parameter
#'
#' @return The updated object with new bounds
#'
#' @details
#' Bounds are given on the natural scale, as `c(lower, upper)`, for parameters the object owns (a shared parameter is bounded through the submodel that owns it). They are `[-Inf, Inf]` by default, for the built-in models as for user-built ones ([GrowthSubModel()]), and must be set before fitting ([fit_csd()], [fit_csd_fixed_t()], [fit_wasserstein_fixed_t()]):
#' - a parameter optimised on the log scale (status `"optim.log"`) needs bounds >= 0, otherwise the fit stops with an error;
#' - a parameter with status `"optim.logit"` or `"optim.probit"` needs finite bounds, checked when the status is set;
#' - finite bounds on every optimised parameter are recommended, and required for a multi-start fit (`opts$n_starts > 1`), whose starting points are drawn within them.
#'
#' The population fits of **metamatspop** do not use these bounds: the population distribution of each parameter replaces them.
#'
#' @examples
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12)
#' model <- set_param_bounds(
#'   model,
#'   pt = list(alpha = c(0.001, 0.08)),
#'   dissemination = list(mu = c(1e-15, 1e-8))
#' )
#' get_param_bounds(model)
#'
#' @seealso [get_param_bounds()], [set_param_optim()], `vignette("parameter-fitting")`
#'
#' @export
set_param_bounds <- function(self, ...){
  UseMethod("set_param_bounds", self)
}


#' Set model data
#'
#' Sets new data in a model object. Can set tumor data and/or time-to-event data.
#'
#' @param self [ModelObject] Model object
#' @param tumor \[data.frame\] Tumor measurement data to set
#' @param tte \[data.frame\] Time-to-event data to set
#' @param ... Additional arguments passed to methods
#'
#' @return The updated object with new data
#'
#' @seealso [set_data_tumor()], [set_data_tte()], [get_data()]
#'
#' @examples
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12)
#' model <- set_data(model, tumor = tibble::tibble(tumor_id = 0, time = 0, value = diam2cell(20)))
#' get_size_diag(model)
#'
#' @export
set_data <- function(self, ...) {
  UseMethod("set_data", self)
}

#' Set tumor data
#'
#' Sets longitudinal tumor measurement data in the model.
#'
#' @param self [ModelObject] Model object
#' @param ... Data frame containing tumor measurements
#'
#' @return The updated object with new tumor data
#'
#' @seealso [get_data_tumor()], [set_data()]
#'
#' @examples
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12)
#' model <- set_data_tumor(model, tibble::tibble(
#'   tumor_id = c(0, 1),
#'   time = c(0, 365),
#'   value = diam2cell(c(20, 6))
#' ))
#' get_data_tumor(model)
#'
#' @export
set_data_tumor <- function(self, ...) {
  UseMethod("set_data_tumor", self)
}


#' Set time-to-event data
#'
#' Sets time-to-event (survival) data in the model.
#'
#' @param self [ModelObject] Model object
#' @param ... Data frame containing time-to-event data
#'
#' @return The updated object with new time-to-event data
#'
#' @seealso [get_data_tte()], [set_data()]
#'
#' @examples
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12)
#' model <- set_data_tte(model, tibble::tibble(event_id = 1, time = 500, event = 0))
#' get_data_tte(model)
#'
#' @export
set_data_tte <- function(self, ...) {
  UseMethod("set_data_tte", self)
}
