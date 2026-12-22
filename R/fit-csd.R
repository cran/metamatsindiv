# Methods to fit cumulative size distributions

#' Fit on cumulative size distribution
#'
#' fit_csd method for ModelObject. Fits model parameters by minimizing
#' the distance between observed and predicted cumulative size distributions.
#'
#' @param self [ModelObject] Model object
#' @param data [data.frame] New tumor data (optional)
#' @param panel_width [numeric] Width of Simpson integration panels (days)
#' @param min_visible_size [numeric] Detection threshold (cells). The model
#'   still seeds metastases from one cell, but the criterion only compares
#'   predicted and observed metastases of at least this size, and integrates
#'   the cumulative distributions from this size. Observed metastases below it
#'   are dropped with a warning. Default 0: all sizes are compared.
#' @param detection [function] Optional detection curve `p(V)`, vectorised,
#'   returning the probability in \[0, 1\] that a metastasis of size `V` is
#'   detected. Each predicted metastasis then counts for `p(V)` instead of 1.
#'   Default `NULL`: every metastasis above `min_visible_size` is detected.
#' @param max_births [numeric] Largest number of metastases the model may
#'   predict at an observation time; above it the fit errors (class
#'   `err_too_many_births`). See [meta_birth_times()]. Default 1e6.
#' @param opts [list] Optimization options for nloptr
#' @param ... Additional arguments (ignored)
#'
#' @return Updated model object with parameters fitted on csd
#'
#' @details
#' This fitting method compares the cumulative size distribution of observed
#' metastases to the model-predicted distribution. It can handle multiple
#' observation times simultaneously.
#'
#' @section Parameter bounds:
#' Set the bounds of the optimised parameters with [set_param_bounds()] before fitting: they are `[-Inf, Inf]` by default, for the built-in models as for user-built ones. A parameter optimised on the log scale (status `"optim.log"`, the default of `mu`) needs bounds >= 0, otherwise the fit stops with an error (class `err_fit_log_param_bounds`). Finite bounds on every optimised parameter are recommended (an unbounded parameter can drift to values that make no biological sense) and are required for a multi-start fit (`opts$n_starts > 1`). See `vignette("parameter-fitting")`.
#'
#' @seealso [fit_csd_fixed_t()] for fitting at a specific time,
#'   [fit_wasserstein_fixed_t()] for Wasserstein distance fitting
#'
#' @examples
#' # Create data with metastases observations
#' data <- DataIndiv(tumor_data = tibble::tibble(
#'   tumor_id = c(0, 1, 2, 3),
#'   time = c(0, 365, 365, 365),
#'   value = c(diam2cell(15), diam2cell(5), diam2cell(8), diam2cell(3))
#' ))
#'
#' # Create model and fit
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12, data = data)
#' model <- set_param_bounds(
#'   model,
#'   pt = list(alpha = c(0.001, 0.08)),
#'   dissemination = list(mu = c(1e-15, 1e-8))
#' )
#' fitted <- fit_csd(model)
#' get_param_value(fitted, "alpha")
#' get_param_value(fitted, "mu")
#'
#' @export
fit_csd.ModelObject <- function(self, data, panel_width = 80, min_visible_size = 0, detection = NULL, max_births = 1e6, opts = list("algorithm"="NLOPT_LN_SBPLX"), ...) {
  .check_arg(panel_width, "numeric")
  .validate(panel_width, .validate_length)
  .check_arg(min_visible_size, "numeric")
  .validate(min_visible_size, .validate_length)
  .check_arg(detection, "function", null = TRUE)
  .check_arg(max_births, "numeric")
  .validate(max_births, .validate_length)
  .check_arg(opts, "list")

  fit.ModelObject(
    self,
    data = data,
    criteria_factory = .csd_criteria_f,
    panel_width = panel_width,
    min_visible_size = min_visible_size,
    detection = detection,
    max_births = max_births,
    opts = opts,
    criteria_name = "csd"
    )
}


#' Fit model using cumulative size distribution at fixed t
#'
#' @param self [ModelObject] Model object
#' @param data [data.frame] New tumor data (optional)
#' @param time [numeric] The time at which to compute the distance
#' @param panel_width [numeric] Width of Simpson integration panels (days)
#' @param min_visible_size [numeric] Detection threshold (cells). The model
#'   still seeds metastases from one cell, but the criterion only compares
#'   predicted and observed metastases of at least this size, and integrates
#'   the cumulative distributions from this size. Observed metastases below it
#'   are dropped with a warning. Default 0: all sizes are compared.
#' @param detection [function] Optional detection curve `p(V)`, vectorised,
#'   returning the probability in \[0, 1\] that a metastasis of size `V` is
#'   detected. Each predicted metastasis then counts for `p(V)` instead of 1.
#'   Default `NULL`: every metastasis above `min_visible_size` is detected.
#' @param max_births [numeric] Largest number of metastases the model may
#'   predict at an observation time; above it the fit errors (class
#'   `err_too_many_births`). See [meta_birth_times()]. Default 1e6.
#' @param opts [list] Optimization options for nloptr
#' @param ... Additional arguments (ignored)
#'
#' @return Updated model object with parameters fitted using cumulative size distribution distance
#'
#' @details
#' Similar to [fit_csd()], but restricted to observations at a single time point.
#' This can be useful when observations at different time points have
#' different quality or reliability.
#'
#' @section Parameter bounds:
#' Set the bounds of the optimised parameters with [set_param_bounds()] before fitting: they are `[-Inf, Inf]` by default, for the built-in models as for user-built ones. A parameter optimised on the log scale (status `"optim.log"`, the default of `mu`) needs bounds >= 0, otherwise the fit stops with an error (class `err_fit_log_param_bounds`). Finite bounds on every optimised parameter are recommended (an unbounded parameter can drift to values that make no biological sense) and are required for a multi-start fit (`opts$n_starts > 1`). See `vignette("parameter-fitting")`.
#'
#' @seealso [fit_csd()] for multi-timepoint fitting,
#'   [fit_wasserstein_fixed_t()] for Wasserstein distance fitting
#'
#' @keywords internal
#' @export
fit_csd_fixed_t.ModelObject <- function(self, data, time, panel_width = 80, min_visible_size = 0, detection = NULL, max_births = 1e6, opts = list("algorithm"="NLOPT_LN_SBPLX"), ...) {
  
  if(!rlang::is_missing(time)){
    .check_arg(time, "numeric")
    .validate(time, .validate_length)
  }
  
  .check_arg(panel_width, "numeric")
  .validate(panel_width, .validate_length)
  .check_arg(min_visible_size, "numeric")
  .validate(min_visible_size, .validate_length)
  .check_arg(detection, "function", null = TRUE)
  .check_arg(max_births, "numeric")
  .validate(max_births, .validate_length)
  .check_arg(opts, "list")

  fit.ModelObject(
    self,
    data = data,
    criteria_factory = .csd_fixed_time_criteria,
    time = time,
    panel_width = panel_width,
    min_visible_size = min_visible_size,
    detection = detection,
    max_births = max_births,
    opts = opts,
    criteria_name = "csd_fixed_t"
  )
}


#' Cumulative size distribution criteria
#'
#' @param self [ModelObject] Model object
#' @param panel_width [numeric] Width of Simpson integration panels (days)
#' @param min_visible_size [numeric] Detection threshold (cells), see [fit_csd()]
#' @param detection [function] Optional detection curve `p(V)`, see [fit_csd()]
#' @param max_births [numeric] Largest number of predicted metastases, see
#'   [meta_birth_times()]
#'
#' @return A criteria function to be optimized
#' @keywords internal
.csd_criteria_f <- function(self, panel_width, min_visible_size = 0, detection = NULL, max_births = 1e6) {
  data <- self %>%
    get_data_tumor() %>%
    dplyr::filter(.data[["tumor_id"]] != 0)

  # Only metastases large enough to be seen are compared. The model itself
  # still seeds them from one cell.
  if (any(data$value < min_visible_size)) {
    cli::cli_warn("Some of the data is smaller than the stated visible size and will be ignored!")
    data <- dplyr::filter(data, .data[["value"]] >= min_visible_size)
  }

  function(param) {
    self <- .set_param_optim_value(self, param, optim_untransform = TRUE, .check_values = FALSE)

    tryCatch(.csd_value(self, data, panel_width, min_visible_size, detection, max_births),
             err_too_many_births = .too_many_births_penalty)
  }
}

# Log of the CSD distance summed over the observation times.
.csd_value <- function(self, data, panel_width, min_visible_size, detection, max_births) {
  # vapply, not purrr::map_dbl: purrr wraps errors, which would hide the
  # err_too_many_births class from the criterion's handler.
  residuals <- vapply(unique(data$time), function(t) {
    # Only metastases born early enough to reach the threshold by t are
    # simulated; the filter below keeps the comparison exact at the boundary.
    predicted_distrib = meta_distrib(self, t, min_size = max(min_visible_size, 1),
                                     panel_width = panel_width, max_births = max_births)
    predicted_distrib = predicted_distrib[predicted_distrib >= min_visible_size]
    data_distrib = data %>% filter(.data[["time"]] == t) %>% pull(.data[["value"]])

    # Each predicted metastasis counts for its detection probability.
    w_model <- if (is.null(detection)) rep.int(1, length(predicted_distrib)) else detection(predicted_distrib)

    z = c(predicted_distrib, data_distrib)
    w_pred <- if(length(data_distrib) > 0) rep.int(-1, length(data_distrib)) else NULL
    w = c(w_model, w_pred)

    # Cumulative distributions compared from the detection threshold up.
    idx = order(z, decreasing = TRUE)
    z_tilde  = c(z[idx], min_visible_size)
    
    sum(abs(cumsum(w[idx]))^2 * abs(diff(z_tilde)))
  }, numeric(1))
  log(sum(residuals))
}


.prepare_data_csd <- function(self, data, only_true_data = FALSE) {
  t_diag <- get_t_diag(self)

  t_birth_missing <- time_to_growth(
    self,
    data[!data$true_data, ]$value,
    type = "meta"
  )

  data[!data$true_data, "value"] <- growth(
    self,
    t_birth_missing + data[!data$true_data, ]$time_computation,
    type = "meta"
  )

  data <- data %>%
    dplyr::arrange(.data[["time"]], dplyr::desc(.data[["value"]])) %>%
    dplyr::group_by(.data[["time"]]) %>%
    dplyr::mutate(idx = dplyr::row_number())

  t_birth <- time_to_growth(self, data$value, birth_time = 0, t_diag = -1, type = "meta")

  data$time_N <- data$time_computation + t_diag - t_birth

  if(only_true_data){
    data <- dplyr::filter(data, .data[["true_data"]])
  }
  data <- dplyr::arrange(data, .data[["time_N"]])

  return(data)
}


#' Cumulative size distribution at fixed time criteria
#'
#' @param self [ModelObject] Model object
#' @param data [data.frame] The data to optimize on
#' @param time [numeric] Time at which to compute the distribution
#' @param panel_width [numeric] Width of Simpson integration panels (days)
#' @param ... Passed to `.csd_criteria_f()` (`min_visible_size`, `detection`, `max_births`)
#'
#' @return A criteria function to be optimized
#' @keywords internal
.csd_fixed_time_criteria <- function(self, data, time, panel_width, ...) {
  # Prepare data
  data_pt <- self %>%
    get_data_tumor() %>%
    dplyr::filter(.data[["tumor_id"]] == 0)
  
  if (rlang::is_missing(time)) {
    time <- self %>%
      get_data_tumor() %>%
      dplyr::filter(.data[["tumor_id"]] != 0) %>%
      dplyr::pull(.data[["time"]]) %>%
      unique()

    if (length(time) != 1) {
      stop_fit_ambiguous_time(length(time))
    }
  }

  data_at_time <- self %>%
    get_data_tumor() %>%
    dplyr::filter(.data[["tumor_id"]] != 0,  .data[["time"]] == .env[["time"]])

  if (nrow(data_at_time) == 0) {
    stop_data_time_not_found(time)
  }

  data <- bind_rows(data_pt, data_at_time)
  self <- set_data_tumor(self, data)

  .csd_criteria_f(self = self, panel_width = panel_width, ...)
}