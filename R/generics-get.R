#' Get tumor size at diagnosis
#'
#' Retrieves the primary tumor size at the time of diagnosis from the model data.
#'
#' @param self [ModelObject] Model object containing tumor data
#' @param ... Extra arguments for methods
#'
#' @return \[numeric\] Tumor size at diagnosis in number of cells
#'
#' @seealso [get_t_diag()] for time of diagnosis
#'
#' @examples
#' data <- DataIndiv(tumor_data = tibble::tibble(
#'   tumor_id = c(0, 1, 2),
#'   time = c(0, 365, 365),
#'   value = diam2cell(c(15, 5, 8))
#' ))
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12, data = data)
#' get_size_diag(model)
#' cell2diam(get_size_diag(model))  # in mm
#'
#' @export
get_size_diag <- function(self, ...) {
  UseMethod("get_size_diag", self)
}

#' Get time of diagnosis
#'
#' Computes the time from tumor initiation to diagnosis based on the model
#' growth function and the tumor size at diagnosis.
#'
#' @param self [ModelObject] Model object
#' @param ... Extra arguments for methods
#'
#' @return \[numeric\] Time from tumor initiation to diagnosis in days
#'
#' @seealso [get_size_diag()] for size at diagnosis
#'
#' @examples
#' data <- DataIndiv(tumor_data = tibble::tibble(
#'   tumor_id = c(0, 1, 2),
#'   time = c(0, 365, 365),
#'   value = diam2cell(c(15, 5, 8))
#' ))
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12, data = data)
#' get_t_diag(model) / 365  # in years
#'
#' @export
get_t_diag <- function(self, ...) {
  UseMethod("get_t_diag", self)
}

#' Get indexes of parameters to optimize
#'
#' Returns the indices (positions) in the parameter vector of parameters
#' that are marked for optimization.
#'
#' @param self \[object\] The object to get indexes from
#' @param ... Extra arguments for methods
#'
#' @return \[integer\] Vector of parameter indices to optimize
#'
#' @details
#' Parameters with status "optim" or "optim.log" are included.
#' This is used internally during model fitting to identify which
#' parameters should be varied by the optimizer.
#'
#' @seealso [get_idx_optim_log()] for log-transformed parameters,
#'   [get_param_optim()] for parameter values
#'
#' @keywords internal
get_idx_optim <- function(self, ...) {
  UseMethod("get_idx_optim", self)
}

#' Get indexes of log-transformed parameters
#'
#' Returns the indices of parameters that are optimized on a log scale.
#' These parameters have status "optim.log".
#'
#' @param self \[object\] The object to get indexes from
#' @param ... Extra arguments for methods
#'
#' @return \[integer\] Vector of parameter indices optimized on log scale
#'
#' @details
#' Log transformation is useful for parameters that must be positive
#' (e.g., growth rates, dissemination coefficients). During optimization,
#' these parameters are transformed to log scale for unconstrained optimization.
#'
#' @seealso [get_idx_optim()] for all optimized parameters
#'
#' @keywords internal
get_idx_optim_log <- function(self, ...) {
  UseMethod("get_idx_optim_log", self)
}

#' Get indexes of logit-transformed parameters
#'
#' Returns the indices of parameters that are optimized on a logit scale.
#' These parameters have status "optim.logit".
#'
#' @param self \[object\] The object to get indexes from
#' @param ... Extra arguments for methods
#'
#' @return \[integer\] Vector of parameter indices optimized on logit scale
#'
#' @details
#' Logit transformation is useful for parameters bounded on an interval (a, b).
#' The parameter is mapped to the full real line using: logit((x-a)/(b-a)).
#' Finite bounds are required for logit-transformed parameters.
#'
#' @seealso [get_idx_optim()], [get_idx_optim_log()], [get_idx_optim_probit()]
#'
#' @keywords internal
get_idx_optim_logit <- function(self, ...) {
  UseMethod("get_idx_optim_logit", self)
}

#' Get indexes of probit-transformed parameters
#'
#' Returns the indices of parameters that are optimized on a probit scale.
#' These parameters have status "optim.probit".
#'
#' @param self \[object\] The object to get indexes from
#' @param ... Extra arguments for methods
#'
#' @return \[integer\] Vector of parameter indices optimized on probit scale
#'
#' @details
#' Probit transformation is useful for parameters bounded on an interval (a, b).
#' The parameter is mapped to the full real line using: qnorm((x-a)/(b-a)).
#' Finite bounds are required for probit-transformed parameters.
#'
#' @seealso [get_idx_optim()], [get_idx_optim_log()], [get_idx_optim_logit()]
#'
#' @keywords internal
get_idx_optim_probit <- function(self, ...) {
  UseMethod("get_idx_optim_probit", self)
}

#' Get indexes of primary tumor parameters
#'
#' Returns the indices of parameters related to primary tumor growth.
#'
#' @param self \[object\] The object to get indexes from
#' @param ... Extra arguments for methods
#'
#' @return \[integer\] Vector of primary tumor parameter indices
#'
#' @seealso [get_idx_meta()], [get_idx_dissemination()], [get_param_growth_pt()]
#'
#' @keywords internal
#' @export
get_idx_pt <- function(self, ...) {
  UseMethod("get_idx_pt", self)
}

#' Get indexes of metastasis parameters
#'
#' Returns the indices of parameters related to metastasis growth.
#'
#' @param self \[object\] The object to get indexes from
#' @param ... Extra arguments for methods
#'
#' @return \[integer\] Vector of metastasis parameter indices
#'
#' @seealso [get_idx_pt()], [get_idx_dissemination()], [get_param_growth_meta()]
#'
#' @keywords internal
#' @export
get_idx_meta <- function(self, ...) {
  UseMethod("get_idx_meta", self)
}

#' Get indexes of dissemination parameters
#'
#' Returns the indices of parameters related to metastatic dissemination.
#'
#' @param self \[object\] The object to get indexes from
#' @param ... Extra arguments for methods
#'
#' @return \[integer\] Vector of dissemination parameter indices
#'
#' @seealso [get_idx_pt()], [get_idx_meta()], [get_param_dissemination()]
#'
#' @keywords internal
#' @export
get_idx_dissemination <- function(self, ...) {
  UseMethod("get_idx_dissemination", self)
}

#' Get values of parameters to optimize
#'
#' Returns the current values of parameters marked for optimization.
#'
#' @param self \[object\] The object to get parameters from
#' @param ... Extra arguments for methods
#'
#' @return \[numeric\] Vector of optimizable parameter values
#'
#' @seealso [get_idx_optim()] for parameter indices, [set_param()] for setting values
#'
#' @keywords internal
get_param_optim <- function(self, ...) {
  UseMethod("get_param_optim", self)
}

#' Get the data object
#'
#' Returns the DataIndiv object containing all model data.
#'
#' @param self [ModelObject] Model object
#' @param ... Extra arguments for methods
#'
#' @return [DataIndiv] The data object associated with the model
#'
#' @seealso [get_data_tumor()], [get_data_tte()]
#'
#' @examples
#' model <- Model_Gompertz_resection(
#'   alpha = 0.02, mu = 5e-9, gamma = 0.67, K = 1e12, data = breast_simple
#' )
#' data <- get_data(model)
#' data
#' get_data_tumor(data)
#'
#' @export
get_data <- function(self, ...) {
  UseMethod("get_data", self)
}


#' Get the tumor dataset
#'
#' Returns the longitudinal tumor measurement data.
#'
#' @param self [ModelObject] or [DataIndiv] object
#' @param ... Extra arguments for methods
#'
#' @return \[data.frame\] Tumor data with columns: tumor_id, dim, time, value
#'
#' @seealso [set_data_tumor()], [get_data()]
#'
#' @examples
#' data <- DataIndiv(tumor_data = tibble::tibble(
#'   tumor_id = c(0, 1, 2),
#'   time = c(0, 365, 365),
#'   value = diam2cell(c(15, 5, 8))
#' ))
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12, data = data)
#' get_data_tumor(model)
#'
#' @export
get_data_tumor <- function(self, ...) {
  UseMethod("get_data_tumor", self)
}

#' Get the time-to-event dataset
#'
#' Returns the time-to-event (survival) data.
#'
#' @param self [ModelObject] or [DataIndiv] object
#' @param ... Extra arguments for methods
#'
#' @return \[data.frame\] Time-to-event data with columns: event_id, time, event
#'
#' @seealso [set_data_tte()], [get_data()]
#'
#' @examples
#' data <- DataIndiv(
#'   tumor_data = tibble::tibble(tumor_id = 0, time = 0, value = diam2cell(15)),
#'   tte_data = tibble::tibble(event_id = 1, time = 365, event = 1)
#' )
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12, data = data)
#' get_data_tte(model)
#'
#' @export
get_data_tte <- function(self, ...) {
  UseMethod("get_data_tte", self)
}

#' Get patient covariates
#'
#' Returns the patient-level covariate data.
#'
#' @param self [ModelObject] or [DataIndiv] object
#' @param ... Extra arguments for methods
#'
#' @return \[data.frame\] Covariate data (tibble). Returns empty tibble if no
#'   covariates were provided.
#'
#' @seealso [get_data()], [get_data_tumor()], [get_data_tte()]
#'
#' @examples
#' data <- DataIndiv(
#'   tumor_data = tibble::tibble(tumor_id = 0, time = 0, value = diam2cell(15)),
#'   covariates = tibble::tibble(age = 62, smoker = TRUE)
#' )
#' get_covariates(data)
#'
#' @export
get_covariates <- function(self, ...) {
  UseMethod("get_covariates", self)
}

#' Get parameter value by name
#'
#' Returns the current value of a parameter by its name. This provides top-level
#' named access to parameters without needing to know which submodel owns them.
#'
#' @param self [ModelObject] Model object
#' @param name \[character\] Name of the parameter to retrieve
#' @param ... Extra arguments for methods
#'
#' @return \[numeric\] The parameter value
#'
#' @details
#' This function searches across all submodels (PT growth, meta growth, dissemination)
#' to find the named parameter. Parameter names are unique after ModelObject
#' construction due to automatic name sanitization.
#'
#' If the same parameter name appears as both owned and shared across submodels,
#' they refer to the same index and will return the same value.
#'
#' @seealso [set_param()], [get_param_growth_pt()], [get_param_growth_meta()],
#'   [get_param_dissemination()]
#'
#' @examples
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12)
#' get_param_value(model, "alpha")  # Returns 0.003
#' get_param_value(model, "mu")     # Returns 5e-11
#'
#' @export
get_param_value <- function(self, name, ...) {
  UseMethod("get_param_value", self)
}

#' Get parameter bounds for optimization
#'
#' Returns the lower and upper bounds for optimizable parameters.
#'
#' @param self [ModelObject] or [SubModel] object
#' @param optim_transform \[logical\] If TRUE, returns bounds on transformed scale
#'   (log scale for log-optimized parameters). Default FALSE.
#' @param ... Extra arguments for methods
#'
#' @return \[list\] List with elements:
#'   - lower: numeric vector of lower bounds
#'   - upper: numeric vector of upper bounds
#'   - idx: integer vector of parameter indices
#'
#' @seealso [set_param_bounds()], [get_idx_optim()]
#'
#' @examples
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12)
#' model <- set_param_bounds(model, pt = list(alpha = c(0.001, 0.08)))
#' get_param_bounds(model)
#'
#' # On the scale of the optimizer (log scale for mu)
#' get_param_bounds(model, optim_transform = TRUE)
#'
#' @export
get_param_bounds <- function(self, ...) {
  UseMethod("get_param_bounds", self)
}

#' Get the parameters of a model object
#'
#' Returns the ParameterObject containing parameter definitions.
#'
#' @param self [ModelObject] or [SubModel] object
#' @param type \[character\] Filter parameters by type. One of "free", "shared", or
#'   both (default). See [PARAM_TYPES].
#' @param ... Extra arguments for methods
#'
#' @return [ParameterObject] Parameter definitions including names, indices, types, and status
#'
#' @seealso [get_param_idx()], [get_param_optim()]
#'
#' @examples
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12)
#' # One ParameterObject per submodel
#' get_parameters(model)
#'
#' # Parameters of the primary tumor growth only
#' get_parameters(get_pt_model(model))
#'
#' @export
get_parameters <- function(self, ...) {
  UseMethod("get_parameters", self)
}

#' Get parameter indices
#'
#' Returns a named vector mapping parameter names to their indices.
#'
#' @param self [ParameterObject] or object containing parameters
#'
#' @return \[integer\] Named vector of parameter indices
#'
#' @seealso [get_parameters()]
#'
#' @keywords internal
#' @export
get_param_idx <- function(self) {
  UseMethod("get_param_idx", self)
}

#' Get parameter names
#'
#' Returns the parameter names.
#'
#' @param self [ParameterObject] or object containing parameters
#' @param ... Extra arguments for methods
#'
#' @return \[character\] Vector of parameter names. For a \[ModelObject\],
#'   the names of the parameter vector, in its order (a parameter shared
#'   between submodels appears once).
#'
#' @seealso [get_parameters()], [get_param_idx()]
#'
#' @examples
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12)
#' get_param_names(model)
#'
#' @export
get_param_names <- function(self, ...) {
  UseMethod("get_param_names", self)
}

#' Get parameter types
#'
#' Returns the parameter types (owned or shared).
#'
#' @param self [ParameterObject] or object containing parameters
#'
#' @return \[character\] Named vector of parameter types
#'
#' @seealso [get_parameters()], [PARAM_TYPE_OWNED], [PARAM_TYPE_SHARED]
#'
#' @examples
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12)
#' # alpha and K are shared by the metastasis growth model
#' get_param_type(get_parameters(get_pt_model(model)))
#' get_param_type(get_parameters(get_meta_model(model)))
#'
#' @export
get_param_type <- function(self) {
  UseMethod("get_param_type", self)
}



#' Get parameter optimization status
#'
#' Returns the parameter optimization status.
#'
#' @param self [ParameterObject] or object containing parameters
#'
#' @return \[character\] Named vector of parameter status values
#'
#' @seealso [get_parameters()], [PARAM_STATUS_FIXED], [PARAM_STATUS_OPTIM]
#'
#' @examples
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12)
#' get_param_status(get_parameters(get_pt_model(model)))
#'
#' @export
get_param_status <- function(self) {
  UseMethod("get_param_status", self)
}

#' Get primary tumor model
#'
#' Returns the primary tumor growth submodel.
#'
#' @param self [ModelObject] Model object
#' @param ... Extra arguments for methods
#'
#' @return [GrowthPT] The primary tumor growth submodel
#'
#' @seealso [get_meta_model()], [get_diss_model()]
#'
#' @examples
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12)
#' get_pt_model(model)
#'
#' @export
get_pt_model <- function(self, ...) {
  UseMethod("get_pt_model", self)
}

#' Get metastasis model
#'
#' Returns the metastasis growth submodel.
#'
#' @param self [ModelObject] Model object
#' @param ... Extra arguments for methods
#'
#' @return [GrowthMeta] The metastasis growth submodel
#'
#' @seealso [get_pt_model()], [get_diss_model()]
#'
#' @examples
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12)
#' get_meta_model(model)
#'
#' @export
get_meta_model <- function(self, ...) {
  UseMethod("get_meta_model", self)
}

#' Get dissemination model
#'
#' Returns the dissemination submodel.
#'
#' @param self [ModelObject] Model object
#' @param ... Extra arguments for methods
#'
#' @return [DissFunction] The dissemination submodel
#'
#' @seealso [get_pt_model()], [get_meta_model()]
#'
#' @examples
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12)
#' get_diss_model(model)
#'
#' @export
get_diss_model <- function(self, ...) {
  UseMethod("get_diss_model", self)
}

#' Compute metastasis count over time
#'
#' Computes the cumulative number of metastases as a function of time
#' using numerical integration of the dissemination rate.
#'
#' @param self [ModelObject] Model object
#' @param time_grid \[numeric\] Time points at which to compute metastasis count
#' @param panel_width \[numeric\] Width of Simpson integration panels (days), default: 80
#' @param ... Extra arguments for methods
#'
#' @return \[numeric\] Cumulative metastasis count at each time point
#'
#' @details
#' This function integrates the dissemination rate `d(V(t))` over time to compute the cumulative expected number of metastases.
#'
#' @seealso [meta_birth_times()], [meta_distrib()]
#'
#' @examples
#' data <- DataIndiv(tumor_data = tibble::tibble(
#'   tumor_id = c(0, 1, 2),
#'   time = c(0, 365, 365),
#'   value = diam2cell(c(15, 5, 8))
#' ))
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12, data = data)
#' # Expected number of metastases at diagnosis, 1 and 2 years later (0 = diagnosis)
#' compute_metastasis_count(model, time_grid = c(0, 365, 730))
#'
#' @export
compute_metastasis_count <- function(self, time_grid, panel_width = 80, ...) {
  UseMethod("compute_metastasis_count", self)
}

#' Check if model supports direct integration
#'
#' Returns whether the model can use the direct integration method for
#' computing metastasis counts. This is FALSE for ODE models or models
#' with multi-dimensional PT states.
#'
#' @param self [ModelObject] Model object
#' @param ... Extra arguments for methods
#'
#' @return \[logical\] TRUE if model supports direct integration
#'
#' @details
#' Direct integration is the default method for computing metastasis counts.
#' It requires:
#' - `pt_dim == 1` (scalar PT state)
#' - No ODE-based growth models
#' - No extra_args in dissemination function
#'
#' If any of these conditions are not met, the model requires ODE-based
#' simulation methods (not yet implemented).
#'
#' @examples
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12)
#' supports_direct_integration(model)
#'
#' @export
supports_direct_integration <- function(self, ...) {
  UseMethod("supports_direct_integration", self)
}