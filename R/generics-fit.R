## Fit methods

#' Fit on cumulative size distribution
#'
#' @param self Model object
#' @param ... Arguments passed down to methods
#'
#' @return Updated model object with parameters fitted on csd
#'
#' @examples
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12, data = breast_simple)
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
fit_csd <- function(self, ...) {
  UseMethod("fit_csd", self)
}

#' Fit on cumulative size distribution at fixed time
#'
#' @param self Model object
#' @param ... Arguments passed down to methods
#'
#' @return Updated model object with parameters fitted on csd
#'
#' @examples
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12, data = breast_simple)
#' model <- set_param_bounds(
#'   model,
#'   pt = list(alpha = c(0.001, 0.08)),
#'   dissemination = list(mu = c(1e-15, 1e-8))
#' )
#' # breast_simple observes the metastases 3 years after diagnosis
#' fitted <- fit_csd_fixed_t(model, time = 1095)
#' get_param_value(fitted, "alpha")
#' get_param_value(fitted, "mu")
#'
#' @export
fit_csd_fixed_t <- function(self, ...) {
  UseMethod("fit_csd_fixed_t", self)
}

#' Fit model using wasserstein distance
#'
#' @param self Model object
#' @param ... Arguments passed down to methods
#'
#' @return Updated model object with parameters fitted on csd
#'
#' @examples
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12, data = breast_simple)
#' model <- set_param_bounds(
#'   model,
#'   pt = list(alpha = c(0.001, 0.08)),
#'   dissemination = list(mu = c(1e-15, 1e-8))
#' )
#' fitted <- fit_wasserstein_fixed_t(model, time = 1095)
#' get_param_value(fitted, "alpha")
#' get_param_value(fitted, "mu")
#'
#' @export
fit_wasserstein_fixed_t <- function(self, ...) {
  UseMethod("fit_wasserstein_fixed_t", self)
}

#' General fit method for ModelObject
#'
#' Internal fitting function. End users should use specialized fit functions
#' like [fit_wasserstein_fixed_t()] or [fit_csd()].
#'
#' @param self \[ModelObject\] Model object to fit
#' @param data \[data.frame\] Optional tumor data to use for fitting
#' @param criteria_factory \[function\] Factory function that creates the optimization criterion
#' @param ... Additional arguments passed to criteria_factory
#' @param opts \[list\] Options passed to the nloptr optimizer. `maxeval`
#'   defaults to 5000 and `xtol_rel` to 1e-6 when not given (nloptr's own
#'   defaults, 100 and 1e-4, stop most fits early). Two extra entries are read
#'   here and not passed to nloptr: `n_starts` (default 1), the number of
#'   optimisations to run; the first starts from the current parameter
#'   values, the others from points drawn uniformly within the (transformed)
#'   bounds, which must then be finite. The best run is kept. `seed`
#'   (default `NULL`): seed of the starting-point draws, which then do not
#'   touch the global random stream; without it they use the global stream.
#' @param criteria_name \[character\] Name of the objective function, stored on the fitted object as `fit_criteria_name` next to the optimum value `fit_criteria`. Set by the specialized `fit_*` wrapper ([fit_csd()], [fit_csd_fixed_t()], [fit_wasserstein_fixed_t()]).
#'
#' @return Updated ModelObject with fitted parameters. `fit_info` holds the
#'   optimiser report of the best run: `status`, `message`, `iterations`,
#'   `objective`, `converged` (nloptr status 1 to 4, i.e. not stopped by
#'   `maxeval`/`maxtime` nor failed), the `opts` used, the `seed` (`NA` if
#'   none), and `starts`, a tibble with the starting point `x0`, the
#'   `solution`, objective, status and iterations of every run (`x0` and
#'   `solution` on the optimisation scale).
#'
#' @keywords internal
fit.ModelObject <- function(self, data, criteria_factory, ..., opts, criteria_name = NA_character_) {
  
  if (!rlang::is_missing(data)) {
    .check_arg(data, "data.frame")
    .validate(data, .validate_tumor_data)
    self <- set_data_tumor(self, .prepare_tumor_data(data))
  }

  .minimal_tumor_data(self)

  if (!supports_direct_integration(self)) {
    return(unimplemented("ODE model"))
  }

  criteria <- criteria_factory(self, ...)

  opts <- .fit_opts(opts)
  n_starts <- opts$n_starts
  seed <- opts$seed
  opts$n_starts <- NULL
  opts$seed <- NULL

  # A log-scale parameter with a negative bound (the default lower bound is -Inf) has a NaN bound on the log scale, which nloptr rejects with an obscure message: caught below, hence the warning of log() silenced.
  bounds <- suppressWarnings(get_param_bounds(self, optim_transform = TRUE))
  bad_bounds <- is.nan(bounds$lower) | is.nan(bounds$upper)
  if (any(bad_bounds)) {
    natural_bounds <- get_param_bounds(self)
    stop_fit_log_param_bounds(get_param_names(self)[bounds$idx[bad_bounds]], natural_bounds$lower[bad_bounds], natural_bounds$upper[bad_bounds])
  }
  x0 <- .with_seed(seed, .start_points(get_param_optim(self, optim_transform = TRUE),
                                       bounds$lower, bounds$upper, n_starts))

  runs <- lapply(x0, function(x) {
    nloptr::nloptr(x0 = x, eval_f = criteria, lb = bounds$lower, ub = bounds$upper, opts = opts)
  })
  objectives <- vapply(runs, function(r) r$objective, numeric(1))
  opt_res <- runs[[which.min(objectives)]]
  param_opt <- opt_res$solution

  # Set the optimization result as the new parameter values
  self <- .set_param_optim_value(self, param_opt, optim_untransform = TRUE, .check_values = FALSE)
  self$fit_criteria <- opt_res$objective
  self$fit_criteria_name <- criteria_name
  self$fit_info <- list(
    status = opt_res$status,
    message = opt_res$message,
    iterations = opt_res$iterations,
    objective = opt_res$objective,
    converged = opt_res$status %in% 1:4,
    opts = opts,
    seed = if (is.null(seed)) NA_real_ else seed,
    starts = tibble::tibble(
      x0 = x0,
      solution = lapply(runs, function(r) r$solution),
      objective = objectives,
      status = vapply(runs, function(r) r$status, integer(1)),
      iterations = vapply(runs, function(r) as.numeric(r$iterations), numeric(1))
    )
  )

  if (!self$fit_info$converged) {
    cli::cli_warn(c(
      "The optimiser did not converge for {.val {self$name}}",
      i = "nloptr status {opt_res$status}: {opt_res$message}"
    ))
  }

  return(self)
}

#' Default nloptr options for the individual fits
#'
#' @param opts \[list\] User options; they take precedence over the defaults.
#' @return \[list\] Options with `maxeval`, `xtol_rel` and `n_starts` set.
#' @keywords internal
.fit_opts <- function(opts) {
  defaults <- list(algorithm = "NLOPT_LN_SBPLX", maxeval = 5000, xtol_rel = 1e-6, n_starts = 1)
  c(opts, defaults[setdiff(names(defaults), names(opts))])
}

#' Starting points of a multi-start optimisation
#'
#' @param x0 \[numeric\] First starting point (current parameter values).
#' @param lower,upper \[numeric\] Bounds, on the optimisation scale.
#' @param n_starts \[numeric\] Number of starting points.
#' @return \[list\] `n_starts` numeric vectors: `x0`, then uniform draws
#'   within the bounds.
#' @keywords internal
.start_points <- function(x0, lower, upper, n_starts) {
  if (n_starts <= 1) return(list(x0))
  if (!all(is.finite(lower) & is.finite(upper))) {
    cli::cli_abort("Multi-start (n_starts = {n_starts}) needs finite bounds on every optimised parameter.")
  }
  c(list(x0), lapply(seq_len(n_starts - 1), function(i) stats::runif(length(x0), lower, upper)))
}

#' Evaluate an expression with a given seed, leaving the global RNG as it was
#'
#' @param seed \[numeric\] Seed, or `NULL` to evaluate `expr` on the global
#'   random stream.
#' @param expr Expression to evaluate.
#' @return The value of `expr`.
#' @keywords internal
.with_seed <- function(seed, expr) {
  if (is.null(seed)) return(expr)
  if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    old_seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit(assign(".Random.seed", old_seed, envir = globalenv()), add = TRUE)
  } else {
    on.exit(rm(".Random.seed", envir = globalenv()), add = TRUE)
  }
  set.seed(seed)
  expr
}

#' Criterion value for parameters predicting more than `max_births` metastases
#'
#' The fits catch `err_too_many_births` instead of aborting: a start drawn in
#' the bounds, or an optimiser step, can reach parameters that predict
#' millions of metastases. The value is above any finite criterion (the
#' criteria are logs of finite doubles, at most `log(.Machine$double.xmax)`)
#' and increases with the predicted count, so the optimiser is pushed back
#' towards fewer metastases.
#'
#' @param cnd \[condition\] The `err_too_many_births` condition.
#' @return \[numeric\] Criterion value.
#' @keywords internal
.too_many_births_penalty <- function(cnd) {
  log(.Machine$double.xmax) + log(cnd$n_births / cnd$max_births)
}
