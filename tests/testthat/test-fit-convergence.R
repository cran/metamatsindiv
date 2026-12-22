# Convergence control of the individual fits (nloptr options, status, multi-start).

fit_test_model <- function() {
  tumor_data <- tibble::tibble(
    tumor_id = c(0L, 1L, 2L, 3L),
    time = c(0, 365, 365, 365),
    value = diam2cell(c(15, 5, 8, 3))
  )
  model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12,
                          data = DataIndiv(tumor_data = tumor_data))
  model <- set_param_bounds(model, pt = list(alpha = c(0.001, 0.08)))
  set_param_bounds(model, dissemination = list(mu = c(1e-15, 1e-8)))
}

test_that("nloptr gets explicit maxeval / xtol_rel defaults, user options win", {
  opts <- .fit_opts(list(algorithm = "NLOPT_LN_SBPLX"))
  expect_equal(opts$maxeval, 5000)
  expect_equal(opts$xtol_rel, 1e-6)

  opts <- .fit_opts(list(algorithm = "NLOPT_LN_NELDERMEAD", maxeval = 10))
  expect_equal(opts$algorithm, "NLOPT_LN_NELDERMEAD")
  expect_equal(opts$maxeval, 10)
  expect_equal(opts$xtol_rel, 1e-6)
})

test_that("the fitted object stores the optimiser status and iterations", {
  fitted <- fit_csd_fixed_t(fit_test_model(), time = 365,
                            opts = list(algorithm = "NLOPT_LN_SBPLX", maxeval = 5))

  info <- fitted$fit_info
  expect_type(info$status, "integer")
  expect_type(info$message, "character")
  expect_equal(info$iterations, 5)
  expect_false(info$converged)  # stopped by maxeval
  expect_equal(info$opts$maxeval, 5)
  expect_equal(fitted$fit_criteria, info$objective)
})

test_that("multi-start keeps the best of n_starts runs drawn within the bounds", {
  set.seed(1)
  fitted <- fit_csd_fixed_t(fit_test_model(), time = 365,
                            opts = list(algorithm = "NLOPT_LN_SBPLX", maxeval = 5, n_starts = 3))

  starts <- fitted$fit_info$starts
  expect_equal(nrow(starts), 3)
  expect_equal(fitted$fit_criteria, min(starts$objective))

  bounds <- get_param_bounds(fit_test_model(), optim_transform = TRUE)
  x0 <- do.call(rbind, starts$x0)
  expect_true(all(t(x0) >= bounds$lower & t(x0) <= bounds$upper))
  # The first start is the user's initial values.
  expect_equal(starts$x0[[1]], get_param_optim(fit_test_model(), optim_transform = TRUE))
})

test_that("multi-start needs finite bounds", {
  model <- fit_test_model()
  bounds <- get_param_bounds(model, optim_transform = TRUE)
  expect_error(
    .start_points(get_param_optim(model, optim_transform = TRUE),
                  lower = c(-Inf, bounds$lower[-1]), upper = bounds$upper, n_starts = 2),
    "finite bounds"
  )
})

test_that("a log-scale parameter left with the default bounds stops the fit with a clear error", {
  # The default bounds are [-Inf, Inf]: log(-Inf) is NaN, which nloptr rejects with an obscure message.
  tumor_data <- tibble::tibble(tumor_id = c(0L, 1L, 2L, 3L), time = c(0, 365, 365, 365), value = diam2cell(c(15, 5, 8, 3)))
  model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12, data = DataIndiv(tumor_data = tumor_data))
  expect_error(fit_csd_fixed_t(model, time = 365), class = "err_fit_log_param_bounds")
  expect_error(fit_csd_fixed_t(model, time = 365), "mu")

  # A lower bound >= 0 is enough, even with alpha unbounded on the linear scale.
  model <- set_param_bounds(model, dissemination = list(mu = c(0, Inf)))
  expect_no_error(fit_csd_fixed_t(model, time = 365, opts = list(algorithm = "NLOPT_LN_SBPLX", maxeval = 5)))
})

test_that("opts$seed makes the multi-start reproducible without touching the global RNG", {
  opts <- list(algorithm = "NLOPT_LN_SBPLX", maxeval = 5, n_starts = 3, seed = 42)

  set.seed(1)
  before <- stats::runif(1)
  set.seed(1)
  fit_a <- suppressWarnings(fit_csd_fixed_t(fit_test_model(), time = 365, opts = opts))
  after <- stats::runif(1)
  fit_b <- suppressWarnings(fit_csd_fixed_t(fit_test_model(), time = 365, opts = opts))

  expect_equal(fit_a$fit_info$starts$x0, fit_b$fit_info$starts$x0)
  expect_equal(fit_a$fit_criteria, fit_b$fit_criteria)
  expect_equal(fit_a$fit_info$seed, 42)
  expect_null(fit_a$fit_info$opts$seed)
  # The global stream continues as if the fit had drawn nothing.
  expect_equal(after, before)
})

test_that("fit_info$starts reports the solution of every run", {
  set.seed(1)
  fitted <- suppressWarnings(fit_csd_fixed_t(fit_test_model(), time = 365,
                            opts = list(algorithm = "NLOPT_LN_SBPLX", maxeval = 5, n_starts = 3)))

  starts <- fitted$fit_info$starts
  expect_length(starts$solution, 3)
  best <- starts$solution[[which.min(starts$objective)]]
  expect_equal(best, get_param_optim(fitted, optim_transform = TRUE), ignore_attr = TRUE)
  expect_true(is.na(fitted$fit_info$seed))
})
