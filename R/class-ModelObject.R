#' ModelObject
#'
#' Creates an Object of class ModelObject. This class represents a complete
#' individual model that can be used to be fitted to data.
#'
#' @param name \[character\] A human readable name for the model
#' @param pt_growth [GrowthPT] Submodel for the primary tumor growth
#' @param meta_growth [GrowthMeta] Submodel for the metastases growth
#' @param dissemination [DissFunction] Submodel for the dissemination of new
#'   metastases
#' @param initial_param \[numeric\] Vector of the initial parameter values. Length
#'   must be at least as large as the maximum parameter index used by submodels.
#' @param data [DataIndiv] Patient data for the model (optional)
#' @param options [Option] Model options (optional)
#'
#' @return [ModelObject] A newly constructed ModelObject containing:
#'   - `name`: human readable model name
#'   - `pt_growth`: GrowthPT submodel
#'   - `meta_growth`: GrowthMeta submodel
#'   - `dissemination`: DissFunction submodel
#'   - `parameters_value`: numeric vector of all parameter values
#'   - `data`: DataIndiv object
#'   - `options`: Option object
#'
#' @details
#' ModelObject is the main orchestrator class for tumor-metastasis models in
#' metamatsindiv. It combines three submodels into a complete model that can simulate
#' metastatic progression and be fitted to clinical data.
#'
#' **Model Components:**
#'
#' 1. **Primary Tumor Growth (GrowthPT)**: Defines how the primary tumor grows
#'    over time. The function `V_PT(t)` gives tumor size at time t.
#'
#' 2. **Metastasis Growth (GrowthMeta)**: Defines how metastases grow after
#'    being seeded. Each metastasis starts at size 1 cell at its birth time.
#'
#' 3. **Dissemination (DissFunction)**: Defines the rate at which new metastases
#'    are seeded as a function of primary tumor size: `d(V_PT)`.
#'
#' **Parameter Vector System:**
#'
#' All parameters are stored in a single vector (`parameters_value`). Each
#' submodel's ParameterObject contains indices into this vector. This design:
#' - Allows parameter sharing (same index = same parameter)
#' - Simplifies optimization (single parameter vector to optimize)
#' - Requires careful index management when building custom models
#'
#' **Typical Workflow:**
#'
#' 1. Create model with initial parameters and data
#' 2. Set which parameters to optimize (`set_param_optim()`)
#' 3. Set parameter bounds (`set_param_bounds()`)
#' 4. Fit to data (`fit_csd()` or `fit_wasserstein_fixed_t()`)
#' 5. Visualize results (`plot()`)
#'
#' **Pre-built Models:**
#'
#' For convenience, use pre-built models from metamatsindiv:
#' - `Model_Gompertz()` for basic Gompertz + proportional dissemination
#' - `Model_Exponential()` for exponential growth
#'
#' @seealso [fit_csd()], [fit_wasserstein_fixed_t()] for fitting models to data,
#'   [plot.ModelObject()] for visualization,
#'   [meta_distrib()] for computing predicted metastasis distributions,
#'   [growth()], [time_to_growth()] for growth computations
#'
#' @examples
#' # Create patient data
#' data <- DataIndiv(tumor_data = tibble::tibble(
#'   tumor_id = c(0, 1, 2),
#'   time = c(0, 365, 365),
#'   value = c(diam2cell(15), diam2cell(5), diam2cell(8))
#' ))
#'
#' # Use pre-built simple model
#' model <- Model_Gompertz(
#'   alpha = 0.003,
#'   mu = 5e-11,
#'   K = 1e12,
#'   data = data
#' )
#'
#' # Fit to data (alpha and mu are optimized, within bounds)
#' model <- set_param_bounds(
#'   model,
#'   pt = list(alpha = c(0.001, 0.08)),
#'   dissemination = list(mu = c(1e-15, 1e-8))
#' )
#' fitted <- fit_csd(model)
#'
#' # Visualize
#' plot(fitted)
#'
#' @export
ModelObject <- function(name, pt_growth, meta_growth, dissemination, initial_param, data = NULL , options = Option()) {

  .check_arg(name, "character")
  .validate(name, .validate_length)

  .check_arg(pt_growth, "GrowthPT")
  .check_arg(meta_growth, "GrowthMeta")
  .check_arg(initial_param, "numeric")
  .check_arg(data, "DataIndiv", null = TRUE)
  .check_arg(options, "Option", null = TRUE)

  if (is.null(data)) data <- DataIndiv()


  n_param <- length(initial_param)
  if(max(pt_growth$parameters$idx, na.rm = TRUE) > n_param) {
    stop_model_param_index_mismatch("PT growth", n_param, max(pt_growth$parameters$idx, na.rm = TRUE))
  }
  if(max(meta_growth$parameters$idx, na.rm = TRUE) > n_param) {
    stop_model_param_index_mismatch("meta growth", n_param, max(meta_growth$parameters$idx, na.rm = TRUE))
  }
  if(max(dissemination$parameters$idx, na.rm = TRUE) > n_param) {
    stop_model_param_index_mismatch("dissemination", n_param, max(dissemination$parameters$idx, na.rm = TRUE))
  }

  # Validate parameter ownership model
  .validate_parameter_ownership(
    pt_params = pt_growth$parameters,
    meta_params = meta_growth$parameters,
    diss_params = dissemination$parameters,
    n_param = n_param
  )

  # Sanitize parameter names to ensure uniqueness
  sanitized <- .sanitize_parameter_names(pt_growth, meta_growth, dissemination)
  pt_growth <- sanitized$pt_growth
  meta_growth <- sanitized$meta_growth
  dissemination <- sanitized$dissemination

  self <- list(
    name = name,
    pt_growth = pt_growth,
    meta_growth = meta_growth,
    dissemination = dissemination,
    parameters_value = initial_param,
    data = data,
    options = options
  )

  class(self) <- "ModelObject"
  return(self)
}


#' @export
time_to_growth.ModelObject <- function(self, x, birth_time = NA, t_diag = NA, type = "PT", ...) {
  .check_arg(x, "numeric")
  .check_arg(type, "character")
  .validate(type, .validate_length)
  .validate(type, .validate_values, values = c("PT", "meta"))

   if (type == "PT")
    return(time_to_growth(self$pt_growth, x, birth_time, t_diag, param = get_param_growth_pt(self)))

  if(type == "meta")
    return(time_to_growth(self$meta_growth, x, birth_time, t_diag, param = get_param_growth_meta(self)))
}

#' @export
growth.ModelObject <- function(self, x, birth_time = NA, t_diag = NA, type = "PT", ...) {
  .check_arg(x, "numeric")
  .check_arg(type, "character")
  .validate(type, .validate_length)
  .validate(type, .validate_values, values = c("PT", "meta"))

  if (type == "PT")
    return(growth(self$pt_growth, x, birth_time, t_diag, param = get_param_growth_pt(self)))

  if(type == "meta")
    return(growth(self$meta_growth, x, birth_time, t_diag, param = get_param_growth_meta(self)))
}

#' @export
meta_birth_times.ModelObject <- function(self, t_max = 40 * 365, panel_width = 80, max_births = 1e6, ...){
  .check_arg(t_max, "numeric")
  .validate(t_max, .validate_length)

  .check_arg(panel_width, "numeric")
  .validate(panel_width, .validate_length)

  .check_arg(max_births, "numeric")
  .validate(max_births, .validate_length)

  if (!supports_direct_integration(self)) {
    return(unimplemented("ODE model"))
  }

  t_diag <- get_t_diag(self)

  # t_max (simulation time) can come out <= 0 -- e.g. when a dormancy-shifted
  # meta growth model pushes the caller's computed window to (near-)zero or
  # negative -- meaning no metastasis is born yet.
  if (t_max <= 0) {
    if (t_max < 0) {
      message(sprintf(
        "meta_birth_times(): t_max = %.4g is negative; returning no births.",
        t_max
      ))
    }
    return(numeric(0))
  }

  # Birth k is the exact time at which N(t) reaches k (simulation time).
  backend <- .model_backend(self, panel_width, t_max = t_max + panel_width)

  # Every expected metastasis is returned; counts above max_births raise an error rather than allocating a huge vector.
  n_births <- floor(compute_N_at(backend, t_max - t_diag))
  if (n_births > max_births) {
    stop_too_many_births(n_births, max_births)
  }

  birth_times(backend, t_max)
}

#' @rdname meta_distrib
#'
#' @param self [ModelObject] Model object
#' @param t \[numeric\] Clinical time at which to compute the metastases distribution
#'   (relative to diagnosis, where diagnosis = 0)
#' @param min_size \[numeric\] Minimum size threshold for metastases
#' @param panel_width \[numeric\] Width of Simpson integration panels (days)
#' @param max_births \[numeric\] Largest number of metastases the model may
#'   predict; above it the call errors (class `err_too_many_births`). Passed
#'   to [meta_birth_times()]. Default 1e6.
#' @param ... Additional arguments (ignored)
#'
#' @export
meta_distrib.ModelObject <- function(self, t, min_size = 1, panel_width = 80, max_births = 1e6, ...) {
  .check_arg(t, "numeric")
  .validate(t, .validate_length)

  .check_arg(min_size, "numeric")
  .validate(min_size, .validate_length)

  .check_arg(panel_width, "numeric")
  .validate(panel_width, .validate_length)

  .check_arg(max_births, "numeric")
  .validate(max_births, .validate_length)

  t_diag = get_t_diag(self)
  t_compute   = t_diag + t - time_to_growth(self, min_size, birth_time = 0, t_diag = -1, type = "meta")
  birth_times = meta_birth_times(self, t_max = t_compute, panel_width = panel_width, max_births = max_births)
  # meta_ages = (t + t_diag) - birth_times (simulation time minus birth time)
  meta_ages = (t + t_diag) - birth_times
  growth(self, meta_ages, birth_time = birth_times, t_diag = t_diag, type = "meta")
}


#' @examples
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12)
#' model <- set_param_bounds(model, pt = list(alpha = c(0.001, 0.08)))
#' check_parameters_inbounds(model)
#'
#' # A value out of its bounds is an error
#' try(set_param(model, pt = c(alpha = 0.5)))
#'
#' @rdname check_parameters_inbounds
#' @export 
check_parameters_inbounds.ModelObject <- function(self, ...) {
  check_parameters_inbounds(self$pt_growth, self$parameters_value)
  check_parameters_inbounds(self$meta_growth, self$parameters_value)
  check_parameters_inbounds(self$dissemination, self$parameters_value)
} 