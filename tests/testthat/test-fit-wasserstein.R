# Tests for fit_wasserstein_fixed_t function

# --- Basic API Tests ---

test_that("fit_wasserstein_fixed_t validates time parameter", {
  model <- test_model_simple()

  expect_error(
    fit_wasserstein_fixed_t(model, time = "invalid"),
    class = "err_invalid_arg"
  )
})

test_that("fit_wasserstein_fixed_t validates panel_width parameter", {
  model <- test_model_simple()

  expect_error(
    fit_wasserstein_fixed_t(model, time = 365, panel_width = "invalid"),
    class = "err_invalid_arg"
  )
})

test_that("fit_wasserstein_fixed_t validates opts parameter", {
  model <- test_model_simple()

  expect_error(
    fit_wasserstein_fixed_t(model, time = 365, opts = "invalid"),
    class = "err_invalid_arg"
  )
})

# --- Error Handling Tests ---

test_that("fit_wasserstein_fixed_t errors when time not in data", {
  skip_on_cran()

  tumor_data <- tibble::tibble(
    tumor_id = c(0L, 1L, 2L),
    time = c(0, 365, 365),
    value = diam2cell(c(15, 5, 8))
  )
  data <- DataIndiv(tumor_data = tumor_data)

  model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12, data = data)

  opts <- list("algorithm" = "NLOPT_LN_SBPLX", "maxeval" = 10)

  expect_error(
    fit_wasserstein_fixed_t(model, time = 730, panel_width = 10, opts = opts),
    class = "err_data_time_not_found"
  )
})

# --- Fitting Tests ---

test_that("fit_wasserstein_fixed_t modifies parameter values", {
  skip_on_cran()

  tumor_data <- tibble::tibble(
    tumor_id = c(0L, 1L, 2L, 3L, 4L, 5L),
    time = c(0, 365, 365, 365, 365, 365),
    value = diam2cell(c(15, 3, 4, 5, 6, 7))
  )
  data <- DataIndiv(tumor_data = tumor_data)

  model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12, data = data)

  # Set bounds for optimized parameters (required for nloptr)
  model <- set_param_bounds(model, pt = list(alpha = c(0.001, 0.08)))
  model <- set_param_bounds(model, dissemination = list(mu = c(1e-15, 1e-8)))

  original_params <- model$parameters_value

  opts <- list(
    "algorithm" = "NLOPT_LN_SBPLX",
    "maxeval" = 50
  )

  fitted <- suppressWarnings(fit_wasserstein_fixed_t(model, time = 365, panel_width = 10, opts = opts))

  # At least one optimized parameter should change
  optim_idx <- get_idx_optim(model)
  expect_false(all(fitted$parameters_value[optim_idx] == original_params[optim_idx]))
})

# --- Criterion Tests ---

test_that("the Wasserstein criterion terms are relative to the observed lesions", {
  observed <- diam2cell(c(5, 8, 12))

  # Perfect prediction: every term is 0.
  expect_equal(.w_criteria_value(observed, observed, d = 1, weights = c(1, 1, 1)), log(0))

  # One lesion missing weighs 1/3 in the count term, whatever the size unit (cells ~1e8 here).
  expect_equal(.w_criteria_value(observed, observed[-1], d = 1, weights = c(0, 0, 1)), log(1/3))
  expect_equal(.w_criteria_value(observed, observed[-1], d = 1, weights = c(0, 1, 0)), log(observed[1] / sum(observed)))

  # Rescaling all sizes leaves the criterion unchanged, so the weights compare quantities without units.
  predicted <- diam2cell(c(4, 9, 10, 15))
  for (d in c(1, 2)) {
    expect_equal(.w_criteria_value(1e3 * observed, 1e3 * predicted, d = d, weights = c(1, 1, 1) / 3),
                 .w_criteria_value(observed, predicted, d = d, weights = c(1, 1, 1) / 3))
  }

  # No predicted lesion: all lesions predicted at size 0, each term is 1.
  expect_equal(.w_criteria_value(observed, numeric(0), d = 1, weights = c(0.2, 0.3, 0.5)), log(1))
})

test_that("fit_wasserstein_fixed_t errors when no observed lesion is visible", {
  tumor_data <- tibble::tibble(tumor_id = c(0L, 1L), time = c(0, 365), value = diam2cell(c(15, 2)))
  model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12, data = DataIndiv(tumor_data = tumor_data))
  model <- set_param_bounds(model, pt = list(alpha = c(0.001, 0.08)), dissemination = list(mu = c(1e-15, 1e-8)))

  expect_error(suppressWarnings(fit_wasserstein_fixed_t(model, time = 365, min_visible_size = diam2cell(5))), class = "err_fit_no_visible_lesion")
})

test_that("the Wasserstein criterion accepts a parameter on its bound after the log transform", {
  tumor_data <- tibble::tibble(tumor_id = c(0L, 1L, 2L), time = c(0, 365, 365), value = diam2cell(c(15, 5, 8)))
  model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12, data = DataIndiv(tumor_data = tumor_data))
  model <- set_param_bounds(model, pt = list(alpha = c(0.001, 0.08)), dissemination = list(mu = c(1e-15, 1e-6)))
  criterion <- .w_criteria_f_1d(model, time = 365, panel_width = 10, d = 1, weights = c(1, 1, 1) / 3, min_visible_size = 0)

  # The optimiser stops on the upper bound of mu on the log scale, and exp(log(1e-6)) is a rounding error above 1e-6, like for fit_csd.
  expect_gt(exp(log(1e-6)), 1e-6)
  expect_no_error(criterion(c(0.003, log(1e-6))))
})

test_that("fit_wasserstein_fixed_t compares all sizes by default, like fit_csd", {
  expect_equal(formals(fit_wasserstein_fixed_t.ModelObject)$min_visible_size, 0)
  expect_equal(formals(fit_wasserstein_fixed_t.ModelObject)$min_visible_size, formals(fit_csd_fixed_t.ModelObject)$min_visible_size)
})
