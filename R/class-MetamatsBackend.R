#' MetamatsBackend
#'
#' Creates an Object of class MetamatsBackend, the C++ backend that computes the expected number of metastases N(t) and related quantities.
#'
#' @param pt_growth [GrowthSubModel] Primary tumor growth model (contains both
#'   growth_f and time_f)
#' @param meta_growth [GrowthSubModel] Metastasis growth model
#' @param dissemination [DissFunction] Dissemination model
#' @param params [numeric] Unified parameter vector
#' @param pt_idx [integer] 0-based indices for PT growth params in the unified vector
#' @param meta_idx [integer] 0-based indices for meta growth params
#' @param diss_idx [integer] 0-based indices for dissemination params
#' @param v_diag [numeric] Primary tumor volume at diagnosis (cells). The backend computes t_diag from it with the inverse PT growth function.
#' @param panel_width [numeric] Simpson integration panel width in days (default 80)
#' @param t_max [numeric] Maximum integration time in days, in simulation time (default 20000)
#'
#' @return [MetamatsBackend] A newly constructed MetamatsBackend object containing:
#'   - `.xptr`: external pointer to C++ MetamatsModel object
#'   - `pt_growth`: reference to PT growth model
#'   - `meta_growth`: reference to meta growth model
#'   - `dissemination`: reference to dissemination model
#'
#' @details
#' MetamatsBackend wraps the C++ MetamatsModel class. N(t) is the integral of d(V_pt(s)) over time, computed with Simpson's rule on panels of width `panel_width`; values between panel endpoints and threshold crossings use a cubic Hermite interpolant. For the built-in Gompertz primary tumor growth with power-law dissemination, N(t) is computed in closed form.
#'
#' @seealso [compute_N()] for computing metastasis count,
#'   [find_threshold_time()] for TTR computation,
#'   [ModelObject] for the high-level model interface
#'
#' @examples
#' model <- Model_Gompertz_power_law(alpha = 0.02, mu = 1e-12, gamma = 1, data = breast_simple)
#' backend <- MetamatsBackend(
#'   get_pt_model(model), get_meta_model(model), get_diss_model(model),
#'   params = model$parameters_value,
#'   pt_idx = as.integer(get_idx_pt(model) - 1),
#'   meta_idx = as.integer(get_idx_meta(model) - 1),
#'   diss_idx = as.integer(get_idx_dissemination(model) - 1),
#'   v_diag = get_size_diag(model)
#' )
#' backend
#'
#' @export
MetamatsBackend <- function(pt_growth,
                            meta_growth,
                            dissemination,
                            params,
                            pt_idx,
                            meta_idx,
                            diss_idx,
                            v_diag,
                            panel_width = 80,
                            t_max = 20000) {
  # Validate inputs
  .check_arg(pt_growth, "GrowthSubModel")
  .check_arg(meta_growth, "GrowthSubModel")
  .check_arg(dissemination, "DissFunction")
  .check_arg(params, "numeric")
  .check_arg(pt_idx, "integer")
  .check_arg(meta_idx, "integer")
  .check_arg(diss_idx, "integer")
  .check_arg(v_diag, "numeric")
  .check_arg(panel_width, "numeric")
  .check_arg(t_max, "numeric")

  # Extract growth and time (inverse) functions from submodels
  pt_growth_info <- .get_function_info(.get_growth_f(pt_growth))
  pt_time_info <- .get_function_info(pt_growth$time_f)
  meta_growth_info <- .get_function_info(.get_growth_f(meta_growth))
  meta_time_info <- .get_function_info(meta_growth$time_f)
  diss_info <- .get_function_info(.get_diss_f(dissemination))

  # Create C++ MetamatsModel object
  # C++ expects 0-based indices; it computes t_diag from v_diag.
  # Functions are passed by external pointer (xptr) because growth functions composed via with_resection()/with_dormancy() have no registered C symbol to look up by name. The symbol/package/is_c of the PT growth and dissemination are used only to decide whether the closed-form GompertzPowerLawModel applies.
  xptr <- cpp_MetamatsModel_create_xptr(
    pt_growth_xptr = pt_growth_info$xptr,
    pt_growth_symbol = pt_growth_info$symbol,
    pt_growth_package = pt_growth_info$package,
    pt_growth_is_c = pt_growth_info$is_c,
    pt_time_xptr = pt_time_info$xptr,
    meta_growth_xptr = meta_growth_info$xptr,
    meta_time_xptr = meta_time_info$xptr,
    diss_xptr = diss_info$xptr,
    diss_symbol = diss_info$symbol,
    diss_package = diss_info$package,
    diss_is_c = diss_info$is_c,
    params = params,
    pt_idx = pt_idx,
    meta_idx = meta_idx,
    diss_idx = diss_idx,
    v_diag = v_diag,
    panel_width = panel_width,
    t_max = t_max
  )

  # Validate the created model
  if (!cpp_MetamatsModel_validate(xptr)) {
    stop("Failed to create MetamatsBackend: validation failed")
  }

  self <- list(
    .xptr = xptr,
    pt_growth = pt_growth,
    meta_growth = meta_growth,
    dissemination = dissemination
  )

  class(self) <- "MetamatsBackend"
  return(self)
}

#' @export
toString.MetamatsBackend <- function(x, ...) {
  cpp_MetamatsModel_to_string(x$.xptr)
}

#' @export
print.MetamatsBackend <- function(x, ...) {
  cat(toString(x))
  invisible(x)
}

#' Compute N(t) - Number of Metastases
#'
#' Computes the expected number of metastases N(t) at the specified time points.
#'
#' @param self [MetamatsBackend] The backend object
#' @param times [numeric] Vector of query time points, in clinical time (days from diagnosis)
#'
#' @return [numeric] Vector of N values at each time point
#'
#' @examples
#' model <- Model_Gompertz_power_law(alpha = 0.02, mu = 1e-12, gamma = 1, data = breast_simple)
#' backend <- MetamatsBackend(
#'   get_pt_model(model), get_meta_model(model), get_diss_model(model),
#'   params = model$parameters_value,
#'   pt_idx = as.integer(get_idx_pt(model) - 1),
#'   meta_idx = as.integer(get_idx_meta(model) - 1),
#'   diss_idx = as.integer(get_idx_dissemination(model) - 1),
#'   v_diag = get_size_diag(model)
#' )
#' # Expected number of metastases at diagnosis, 1 and 2 years after
#' compute_N(backend, c(0, 365, 730))
#'
#' @export
compute_N <- function(self, times) {
  UseMethod("compute_N")
}

#' @export
compute_N.MetamatsBackend <- function(self, times) {
  cpp_MetamatsModel_compute_N(self$.xptr, times)
}

#' Compute N at a Single Time Point
#'
#' @param self [MetamatsBackend] The backend object
#' @param t [numeric] Query time, in clinical time (days from diagnosis)
#'
#' @return [numeric] N(t) value
#'
#' @examples
#' model <- Model_Gompertz_power_law(alpha = 0.02, mu = 1e-12, gamma = 1, data = breast_simple)
#' backend <- MetamatsBackend(
#'   get_pt_model(model), get_meta_model(model), get_diss_model(model),
#'   params = model$parameters_value,
#'   pt_idx = as.integer(get_idx_pt(model) - 1),
#'   meta_idx = as.integer(get_idx_meta(model) - 1),
#'   diss_idx = as.integer(get_idx_dissemination(model) - 1),
#'   v_diag = get_size_diag(model)
#' )
#' compute_N_at(backend, 365)
#'
#' @export
compute_N_at <- function(self, t) {
  UseMethod("compute_N_at")
}

#' @export
compute_N_at.MetamatsBackend <- function(self, t) {
  cpp_MetamatsModel_compute_N_at(self$.xptr, t)
}

#' Find Threshold Crossing Time
#'
#' Finds when N(t) first crosses a given threshold value.
#'
#' @param self [MetamatsBackend] The backend object
#' @param threshold [numeric] The threshold value to find crossing for
#'
#' @return [numeric] Time when N first crosses threshold, in clinical time (days from diagnosis), or Inf if it is not reached before `t_max`
#'
#' @examples
#' model <- Model_Gompertz_power_law(alpha = 0.02, mu = 1e-12, gamma = 1, data = breast_simple)
#' backend <- MetamatsBackend(
#'   get_pt_model(model), get_meta_model(model), get_diss_model(model),
#'   params = model$parameters_value,
#'   pt_idx = as.integer(get_idx_pt(model) - 1),
#'   meta_idx = as.integer(get_idx_meta(model) - 1),
#'   diss_idx = as.integer(get_idx_dissemination(model) - 1),
#'   v_diag = get_size_diag(model)
#' )
#' # When the first metastasis is expected to be seeded (negative: before diagnosis)
#' find_threshold_time(backend, threshold = 1)
#'
#' @export
find_threshold_time <- function(self, threshold) {
  UseMethod("find_threshold_time")
}

#' @export
find_threshold_time.MetamatsBackend <- function(self, threshold) {
  cpp_MetamatsModel_find_threshold_time(self$.xptr, threshold)
}

#' Metastasis Birth Times
#'
#' Times at which the expected number of metastases N(t) first reaches
#' 1, 2, ..., floor(N(T_end)).
#'
#' @param self [MetamatsBackend] The backend object
#' @param T_end [numeric] End of the window, in simulation time (from PT birth)
#'
#' @return [numeric] Increasing vector of birth times, in simulation time
#'
#' @examples
#' model <- Model_Gompertz_power_law(alpha = 0.02, mu = 1e-12, gamma = 1, data = breast_simple)
#' backend <- MetamatsBackend(
#'   get_pt_model(model), get_meta_model(model), get_diss_model(model),
#'   params = model$parameters_value,
#'   pt_idx = as.integer(get_idx_pt(model) - 1),
#'   meta_idx = as.integer(get_idx_meta(model) - 1),
#'   diss_idx = as.integer(get_idx_dissemination(model) - 1),
#'   v_diag = get_size_diag(model)
#' )
#' # Seeding times of the metastases born before diagnosis, in simulation time
#' birth_times(backend, T_end = get_t_diag(model))
#'
#' @export
birth_times <- function(self, T_end) {
  UseMethod("birth_times")
}

#' @export
birth_times.MetamatsBackend <- function(self, T_end) {
  as.numeric(cpp_MetamatsModel_birth_times(self$.xptr, T_end))
}

#' Primary Tumor Volume at Time
#'
#' Evaluates the primary tumor growth function V_pt(t).
#'
#' @param self [MetamatsBackend] The backend object
#' @param t [numeric] Query time
#' @param birth_time [numeric] PT birth time on the clinical clock (default 0)
#'
#' @return [numeric] V_pt(t)
#'
#' @examples
#' model <- Model_Gompertz_power_law(alpha = 0.02, mu = 1e-12, gamma = 1, data = breast_simple)
#' backend <- MetamatsBackend(
#'   get_pt_model(model), get_meta_model(model), get_diss_model(model),
#'   params = model$parameters_value,
#'   pt_idx = as.integer(get_idx_pt(model) - 1),
#'   meta_idx = as.integer(get_idx_meta(model) - 1),
#'   diss_idx = as.integer(get_idx_dissemination(model) - 1),
#'   v_diag = get_size_diag(model)
#' )
#' # PT diameter (mm) at diagnosis
#' cell2diam(pt_volume_at(backend, get_t_diag(model)))
#'
#' @export
pt_volume_at <- function(self, t, birth_time = 0) {
  UseMethod("pt_volume_at")
}

#' @export
pt_volume_at.MetamatsBackend <- function(self, t, birth_time = 0) {
  cpp_MetamatsModel_pt_volume_at(self$.xptr, t, birth_time)
}

#' Primary Tumor Time to Reach Volume
#'
#' Inverse of the PT growth function: time at which V_pt reaches a given volume.
#'
#' @param self [MetamatsBackend] The backend object
#' @param V [numeric] Target volume
#' @param birth_time [numeric] PT birth time on the clinical clock (default 0)
#'
#' @return [numeric] Time at which V_pt = V
#'
#' @examples
#' model <- Model_Gompertz_power_law(alpha = 0.02, mu = 1e-12, gamma = 1, data = breast_simple)
#' backend <- MetamatsBackend(
#'   get_pt_model(model), get_meta_model(model), get_diss_model(model),
#'   params = model$parameters_value,
#'   pt_idx = as.integer(get_idx_pt(model) - 1),
#'   meta_idx = as.integer(get_idx_meta(model) - 1),
#'   diss_idx = as.integer(get_idx_dissemination(model) - 1),
#'   v_diag = get_size_diag(model)
#' )
#' # Age of the PT when it reaches 10 mm
#' pt_time_to_volume(backend, diam2cell(10))
#'
#' @export
pt_time_to_volume <- function(self, V, birth_time = 0) {
  UseMethod("pt_time_to_volume")
}

#' @export
pt_time_to_volume.MetamatsBackend <- function(self, V, birth_time = 0) {
  cpp_MetamatsModel_pt_time_to_volume(self$.xptr, V, birth_time)
}

#' Metastatic Clone Volume at Time
#'
#' Evaluates the metastatic growth function V_meta(t) for a clone born at
#' `birth_time` on the clinical clock.
#'
#' @param self [MetamatsBackend] The backend object
#' @param t [numeric] Query time
#' @param birth_time [numeric] Seeding (birth) time of the metastasis on the
#'   clinical clock
#'
#' @return [numeric] V_meta(t)
#'
#' @examples
#' model <- Model_Gompertz_power_law(alpha = 0.02, mu = 1e-12, gamma = 1, data = breast_simple)
#' backend <- MetamatsBackend(
#'   get_pt_model(model), get_meta_model(model), get_diss_model(model),
#'   params = model$parameters_value,
#'   pt_idx = as.integer(get_idx_pt(model) - 1),
#'   meta_idx = as.integer(get_idx_meta(model) - 1),
#'   diss_idx = as.integer(get_idx_dissemination(model) - 1),
#'   v_diag = get_size_diag(model)
#' )
#' # Diameter (mm) of a metastasis one year after its seeding
#' cell2diam(meta_volume_at(backend, t = 365, birth_time = 0))
#'
#' @export
meta_volume_at <- function(self, t, birth_time) {
  UseMethod("meta_volume_at")
}

#' @export
meta_volume_at.MetamatsBackend <- function(self, t, birth_time) {
  cpp_MetamatsModel_meta_volume_at(self$.xptr, t, birth_time)
}

#' Metastatic Clone Time to Reach Volume
#'
#' Inverse of the metastatic growth function: time at which a clone born at
#' `birth_time` reaches a given volume.
#'
#' @param self [MetamatsBackend] The backend object
#' @param V [numeric] Target volume
#' @param birth_time [numeric] Seeding (birth) time of the metastasis on the
#'   clinical clock
#'
#' @return [numeric] Time at which V_meta = V
#'
#' @examples
#' model <- Model_Gompertz_power_law(alpha = 0.02, mu = 1e-12, gamma = 1, data = breast_simple)
#' backend <- MetamatsBackend(
#'   get_pt_model(model), get_meta_model(model), get_diss_model(model),
#'   params = model$parameters_value,
#'   pt_idx = as.integer(get_idx_pt(model) - 1),
#'   meta_idx = as.integer(get_idx_meta(model) - 1),
#'   diss_idx = as.integer(get_idx_dissemination(model) - 1),
#'   v_diag = get_size_diag(model)
#' )
#' # Time for a metastasis to reach 5 mm
#' meta_time_to_volume(backend, diam2cell(5), birth_time = 0)
#'
#' @export
meta_time_to_volume <- function(self, V, birth_time) {
  UseMethod("meta_time_to_volume")
}

#' @export
meta_time_to_volume.MetamatsBackend <- function(self, V, birth_time) {
  cpp_MetamatsModel_meta_time_to_volume(self$.xptr, V, birth_time)
}

#' Dissemination Rate at Volume
#'
#' Evaluates the dissemination rate d(V) at primary volume V.
#'
#' @param self [MetamatsBackend] The backend object
#' @param V [numeric] Primary tumor volume
#'
#' @return [numeric] d(V)
#'
#' @examples
#' model <- Model_Gompertz_power_law(alpha = 0.02, mu = 1e-12, gamma = 1, data = breast_simple)
#' backend <- MetamatsBackend(
#'   get_pt_model(model), get_meta_model(model), get_diss_model(model),
#'   params = model$parameters_value,
#'   pt_idx = as.integer(get_idx_pt(model) - 1),
#'   meta_idx = as.integer(get_idx_meta(model) - 1),
#'   diss_idx = as.integer(get_idx_dissemination(model) - 1),
#'   v_diag = get_size_diag(model)
#' )
#' # Metastases seeded per day by a 10 mm PT
#' diss_rate(backend, diam2cell(10))
#'
#' @export
diss_rate <- function(self, V) {
  UseMethod("diss_rate")
}

#' @export
diss_rate.MetamatsBackend <- function(self, V) {
  cpp_MetamatsModel_diss_rate(self$.xptr, V)
}

#' Set Parameters
#'
#' Updates the parameter vector.
#'
#' @param self [MetamatsBackend] The backend object
#' @param params [numeric] New parameter vector
#'
#' @return [MetamatsBackend] `self`, invisibly; the parameters are updated in place in the C++ object.
#'
#' @examples
#' model <- Model_Gompertz_power_law(alpha = 0.02, mu = 1e-12, gamma = 1, data = breast_simple)
#' backend <- MetamatsBackend(
#'   get_pt_model(model), get_meta_model(model), get_diss_model(model),
#'   params = model$parameters_value,
#'   pt_idx = as.integer(get_idx_pt(model) - 1),
#'   meta_idx = as.integer(get_idx_meta(model) - 1),
#'   diss_idx = as.integer(get_idx_dissemination(model) - 1),
#'   v_diag = get_size_diag(model)
#' )
#' # Double mu
#' params <- model$parameters_value
#' params[get_idx_dissemination(model)[1]] <- 2e-12
#' set_params(backend, params)
#' compute_N(backend, c(0, 365, 730))
#'
#' @export
set_params <- function(self, params) {
  UseMethod("set_params")
}

#' @export
set_params.MetamatsBackend <- function(self, params) {
  cpp_MetamatsModel_set_params(self$.xptr, params)
  invisible(self)
}
