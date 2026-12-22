#' Fit model using wasserstein distance at fixed t
#'
#' fit_wasserstein_fixed_t method for ModelObject. Fits model parameters by
#' minimizing the Wasserstein distance between observed and predicted
#' metastasis size distributions.
#'
#' @param self [ModelObject] Model object
#' @param data [data.frame] New tumor data (optional)
#' @param time [numeric] The time at which to compute the distance
#' @param panel_width [numeric] Width of Simpson integration panels (days)
#' @param d [numeric] Wasserstein distance order (see [transport::wasserstein1d()])
#' @param weights [numeric] Weights of the three terms of the criterion (see Details). The terms have no unit, so the weights compare them directly.
#' @param min_visible_size [numeric] Detection threshold (cells). The model still seeds metastases from one cell, but the criterion only compares predicted and observed metastases of at least this size. Observed metastases below it are dropped with a warning. Default 0: all sizes are compared, as in [fit_csd()].
#' @param max_births [numeric] Largest number of metastases the model may
#'   predict at `time`; above it the fit errors (class
#'   `err_too_many_births`). See [meta_birth_times()]. Default 1e6.
#' @param opts [list] Optimization options for nloptr
#' @param ... Additional arguments (ignored)
#'
#' @return Updated model object with parameters fitted using wasserstein distance
#'
#' @details
#' The Wasserstein distance (Earth Mover's distance) measures the "cost" of
#' transforming one distribution into another. With \eqn{V_i}, \eqn{i = 1..n}, the observed and \eqn{\tilde V_k}, \eqn{k = 1..\tilde n}, the predicted visible metastases at `time`, the criterion is
#' \deqn{w_1 \frac{W_d(\nu, \tilde\nu)}{(\frac{1}{n}\sum_i V_i^d)^{1/d}} + w_2 \frac{|\sum_i V_i - \sum_k \tilde V_k|}{\sum_i V_i} + w_3 \frac{|n - \tilde n|}{n}}
#' where \eqn{\nu} and \eqn{\tilde\nu} are the empirical distributions of the observed and predicted sizes, so:
#' 1. the Wasserstein distance between the size distributions, relative to the distance between the observed sizes and size 0;
#' 2. the difference in total metastatic burden, relative to the observed burden;
#' 3. the difference in number of metastases, relative to the observed number.
#'
#' Each term is 0 for a perfect prediction and 1 when no metastasis is predicted, whatever the size unit, so the `weights` set the relative importance of the terms. At least one observed metastasis must be visible (class `err_fit_no_visible_lesion` otherwise; [fit_csd_fixed_t()] accepts an empty observation).
#'
#' @section Parameter bounds:
#' Set the bounds of the optimised parameters with [set_param_bounds()] before fitting: they are `[-Inf, Inf]` by default, for the built-in models as for user-built ones. A parameter optimised on the log scale (status `"optim.log"`, the default of `mu`) needs bounds >= 0, otherwise the fit stops with an error (class `err_fit_log_param_bounds`). Finite bounds on every optimised parameter are recommended (an unbounded parameter can drift to values that make no biological sense) and are required for a multi-start fit (`opts$n_starts > 1`). See `vignette("parameter-fitting")`.
#'
#' @seealso [fit_csd()] for cumulative size distribution fitting,
#'   [transport::wasserstein1d()] for the underlying distance computation
#'
#' @examples
#' # Create data with metastases observations at 1 year
#' data <- DataIndiv(tumor_data = tibble::tibble(
#'   tumor_id = c(0, 1, 2, 3),
#'   time = c(0, 365, 365, 365),
#'   value = c(diam2cell(15), diam2cell(5), diam2cell(8), diam2cell(3))
#' ))
#'
#' # Create model and fit using Wasserstein distance
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12, data = data)
#' model <- set_param_bounds(
#'   model,
#'   pt = list(alpha = c(0.001, 0.08)),
#'   dissemination = list(mu = c(1e-15, 1e-8))
#' )
#' fitted <- fit_wasserstein_fixed_t(model, time = 365)
#' get_param_value(fitted, "alpha")
#' get_param_value(fitted, "mu")
#'
#' @export
fit_wasserstein_fixed_t.ModelObject <- function(self, data, time, panel_width = 80, d = 1, weights = c(1/3, 1/3, 1/3), min_visible_size = 0, max_births = 1e6, opts = list("algorithm"="NLOPT_LN_SBPLX"), ...) {
  
  .check_arg(time, "numeric")
  .validate(time, .validate_length)
  .check_arg(panel_width, "numeric")
  .validate(panel_width, .validate_length)
  .check_arg(d, "numeric")
  .validate(d, .validate_length)
  .check_arg(weights, "numeric")
  .validate(weights, .validate_length, length = 3)
  .check_arg(min_visible_size, "numeric")
  .validate(min_visible_size, .validate_length)
  .check_arg(max_births, "numeric")
  .validate(max_births, .validate_length)
  .check_arg(opts, "list")

  fit.ModelObject(
    self, 
    data = data, 
    criteria_factory = .w_criteria_f_1d,
    time = time, 
    panel_width = panel_width,
    d = d,
    weights = weights,
    min_visible_size = min_visible_size,
    max_births = max_births,
    opts = opts,
    criteria_name = "wasserstein_fixed_t"
  )
}


#' Wasserstein distance criteria
#'
#' @param self [ModelObject] Model object
#' @param time [numeric] Time at which to compute the distribution
#' @param panel_width [numeric] Width of Simpson integration panels (days)
#' @param d [numeric] Order of the wasserstein distance
#' @param weights [numeric] Weights for distance components
#' @param min_visible_size [numeric] Minimal size of the tumor to use
#' @param max_births [numeric] Largest number of predicted metastases, see
#'   [meta_birth_times()]
#'
#' @return A criteria function to be optimized
#' @keywords internal
.w_criteria_f_1d <- function(self, time, panel_width, d, weights, min_visible_size, max_births = 1e6) {

  # Prepare data
  data <- self %>%
    get_data_tumor() %>%
    dplyr::filter(.data[["tumor_id"]] != 0, .data[["time"]] == .env[["time"]])

  if (nrow(data) == 0) {
    stop_data_time_not_found(time)
  }

  if (any(data$value < min_visible_size)) {
    cli::cli_warn("Some of the data is smaller than the stated visible size and will be ignored!")
    idx_ignore <- which(data$value < min_visible_size)
    data <- data[-idx_ignore, , drop = FALSE]
  }
  if (nrow(data) == 0) {
    stop_fit_no_visible_lesion(time, min_visible_size)
  }

  # criteria function
  function(param) {
    self <- .set_param_optim_value(self, param, optim_untransform = TRUE, .check_values = FALSE)
    model_distrib = tryCatch(
      meta_distrib(self, time, min_size = max(min_visible_size, 1), panel_width = panel_width, max_births = max_births),
      err_too_many_births = function(cnd) cnd
    )
    if (inherits(model_distrib, "err_too_many_births")) {
      return(.too_many_births_penalty(model_distrib))
    }
    .w_criteria_value(data$value, model_distrib, d, weights)
  }
}

# Log of the weighted Wasserstein criterion. Each term is relative to its value for the observed lesions, so that the weights compare quantities without units (sizes in cells are ~1e8 to 1e11, numbers of lesions ~1 to 10). No predicted lesion counts as all lesions predicted at size 0: each term is then 1.
.w_criteria_value <- function(observed, predicted, d, weights) {
  scale_w <- mean(observed^d)^(1 / d)
  dist <- if (length(predicted) == 0) scale_w else transport::wasserstein1d(observed, predicted, p = d)
  terms <- c(dist / scale_w,
             abs(sum(observed) - sum(predicted)) / sum(observed),
             abs(length(observed) - length(predicted)) / length(observed))
  log(sum(weights * terms))
}