# Tests for fit_csd functions
# Note: Fitting tests are slower, so we keep them focused on API correctness

# --- fit_csd Tests ---

test_that("fit_csd validates panel_width parameter", {
  model <- test_model_simple()

  expect_error(
    fit_csd(model, panel_width = "invalid"),
    class = "err_invalid_arg"
  )
})

test_that("fit_csd validates opts parameter", {
  model <- test_model_simple()

  expect_error(
    fit_csd(model, opts = "invalid"),
    class = "err_invalid_arg"
  )
})

# --- fit_csd_fixed_t Tests ---

test_that("fit_csd_fixed_t validates time parameter", {
  model <- test_model_simple()

  expect_error(
    fit_csd_fixed_t(model, time = "invalid"),
    class = "err_invalid_arg"
  )
})

test_that("fit_csd_fixed_t errors when time not in data", {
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
    fit_csd_fixed_t(model, time = 730, panel_width = 10, opts = opts),  # 730 not in data
    class = "err_data_time_not_found"
  )
})

# --- Fitting Convergence Tests ---

test_that("fit_csd modifies parameter values", {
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

  fitted <- fit_csd(model, panel_width = 10, opts = opts)

  # At least one optimized parameter should change
  optim_idx <- get_idx_optim(model)
  expect_false(all(fitted$parameters_value[optim_idx] == original_params[optim_idx]))
})

# --- Data Update Tests ---

test_that("fit_csd can update data during fitting", {
  skip_on_cran()

  # Initial model without useful metastases data
  model <- test_model_simple()

  # Set bounds for optimized parameters (required for nloptr)
  model <- set_param_bounds(model, pt = list(alpha = c(0.001, 0.08)))
  model <- set_param_bounds(model, dissemination = list(mu = c(1e-15, 1e-8)))

  # New data with metastases
  new_tumor_data <- tibble::tibble(
    tumor_id = c(0L, 1L, 2L),
    time = c(0, 365, 365),
    value = diam2cell(c(15, 5, 8))
  )

  opts <- list(
    "algorithm" = "NLOPT_LN_SBPLX",
    "maxeval" = 10
  )

  fitted <- fit_csd(model, data = new_tumor_data, panel_width = 10, opts = opts)

  # Check that data was updated
  expect_equal(nrow(get_data_tumor(fitted)), 3)
})

# --- Integration Tests ---

test_that("fit_csd respects parameter bounds", {
  skip_on_cran()

  tumor_data <- tibble::tibble(
    tumor_id = c(0L, 1L, 2L, 3L),
    time = c(0, 365, 365, 365),
    value = diam2cell(c(15, 5, 8, 3))
  )
  data <- DataIndiv(tumor_data = tumor_data)

  model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12, data = data)

  # Set bounds
  model <- set_param_bounds(model, pt = list(alpha = c(0.001, 0.08)))
  model <- set_param_bounds(model, dissemination = list(mu = c(1e-15, 1e-8)))

  opts <- list("algorithm" = "NLOPT_LN_SBPLX", "maxeval" = 50)

  fitted <- fit_csd(model, panel_width = 10, opts = opts)

  # Fitted parameters should be within bounds
  alpha_fitted <- get_param_value(fitted, "alpha")
  mu_fitted <- get_param_value(fitted, "mu")

  expect_gte(alpha_fitted, 0.001)
  expect_lte(alpha_fitted, 0.08)
  expect_gte(mu_fitted, 1e-15)
  expect_lte(mu_fitted, 1e-8)
})

# --- panel_width reaches the criterion ---

test_that("the CSD criterion uses the requested panel_width", {
  tumor_data <- tibble::tibble(
    tumor_id = c(0L, 1L, 2L, 3L),
    time = c(0, 365, 365, 365),
    value = diam2cell(c(15, 5, 8, 3))
  )
  model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12,
                          data = DataIndiv(tumor_data = tumor_data))
  model <- set_param_bounds(model, pt = list(alpha = c(0.001, 0.08)))
  model <- set_param_bounds(model, dissemination = list(mu = c(1e-15, 1e-8)))

  seen <- numeric(0)
  real_meta_distrib <- meta_distrib
  local_mocked_bindings(meta_distrib = function(self, t, ...) {
    pw <- list(...)$panel_width
    seen <<- c(seen, if (is.null(pw)) NA_real_ else pw)
    real_meta_distrib(self, t, ...)
  })

  fit_csd_fixed_t(model, time = 365, panel_width = 5,
                  opts = list(algorithm = "NLOPT_LN_SBPLX", maxeval = 3))

  expect_gt(length(seen), 0)
  expect_true(all(seen == 5))
})

# --- Detection threshold in the CSD criterion ---

csd_test_model <- function(meta_mm = c(5, 8, 3)) {
  tumor_data <- tibble::tibble(
    tumor_id = c(0L, seq_along(meta_mm)),
    time = c(0, rep(365, length(meta_mm))),
    value = diam2cell(c(15, meta_mm))
  )
  model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12,
                          data = DataIndiv(tumor_data = tumor_data))
  model <- set_param_bounds(model, pt = list(alpha = c(0.001, 0.08)))
  set_param_bounds(model, dissemination = list(mu = c(1e-15, 1e-8)))
}

# CSD distance between predicted and observed sizes, integrated from `lower`.
csd_reference <- function(pred, obs, lower = 0, w_pred = rep(1, length(pred))) {
  z <- c(pred, obs)
  w <- c(w_pred, rep(-1, length(obs)))
  idx <- order(z, decreasing = TRUE)
  log(sum(cumsum(w[idx])^2 * abs(diff(c(z[idx], lower)))))
}

test_that("the CSD criterion only compares sizes above min_visible_size", {
  model <- csd_test_model(meta_mm = c(5, 8))
  v_det <- diam2cell(4)
  pred <- diam2cell(c(0.1, 1, 2, 6, 9))
  local_mocked_bindings(meta_distrib = function(self, t, ...) pred)

  x0 <- get_param_optim(model, optim_transform = TRUE)
  crit <- .csd_criteria_f(model, panel_width = 80, min_visible_size = v_det)

  expect_equal(crit(x0), csd_reference(diam2cell(c(6, 9)), diam2cell(c(5, 8)), lower = v_det))
})

test_that("by default the CSD criterion compares all sizes, from 0", {
  model <- csd_test_model(meta_mm = c(5, 8))
  pred <- diam2cell(c(0.1, 1, 2, 6, 9))
  local_mocked_bindings(meta_distrib = function(self, t, ...) pred)

  x0 <- get_param_optim(model, optim_transform = TRUE)
  crit <- .csd_criteria_f(model, panel_width = 80)

  expect_equal(crit(x0), csd_reference(pred, diam2cell(c(5, 8))))
})

test_that("observed metastases below min_visible_size are dropped with a warning", {
  model <- csd_test_model(meta_mm = c(2, 5, 8))
  pred <- diam2cell(c(6, 9))
  local_mocked_bindings(meta_distrib = function(self, t, ...) pred)

  expect_warning(
    crit <- .csd_criteria_f(model, panel_width = 80, min_visible_size = diam2cell(4)),
    "smaller than"
  )
  x0 <- get_param_optim(model, optim_transform = TRUE)
  expect_equal(crit(x0), csd_reference(pred, diam2cell(c(5, 8)), lower = diam2cell(4)))
})

test_that("a detection curve weights the predicted metastases", {
  model <- csd_test_model(meta_mm = c(5, 8))
  pred <- diam2cell(c(1, 6, 9))
  local_mocked_bindings(meta_distrib = function(self, t, ...) pred)
  p_detect <- function(V) ifelse(V > diam2cell(7), 1, 0.5)

  x0 <- get_param_optim(model, optim_transform = TRUE)
  crit <- .csd_criteria_f(model, panel_width = 80, detection = p_detect)

  expect_equal(crit(x0), csd_reference(pred, diam2cell(c(5, 8)), w_pred = p_detect(pred)))
})

# Gompertz x power law, 40 mm PT, ~11,600 metastases at diagnosis of which
# ~4,200 reach 3 mm by day 30.
csd_large_model <- function() {
  tumor_data <- tibble::tibble(
    tumor_id = c(0L, 1L, 2L),
    time = c(0, 30, 30),
    value = diam2cell(c(40, 5, 8))
  )
  Model_Gompertz_resection(alpha = 0.03, mu = 1, gamma = 0.1,
                           data = DataIndiv(tumor_data = tumor_data))
}

test_that("the thresholded criterion equals the comparison of all predicted sizes above it", {
  model <- csd_large_model()
  v_det <- diam2cell(3)
  x0 <- get_param_optim(model, optim_transform = TRUE)

  pred_all <- meta_distrib(model, 30)
  expected <- csd_reference(pred_all[pred_all >= v_det], diam2cell(c(5, 8)), lower = v_det)

  crit <- .csd_criteria_f(model, panel_width = 80, min_visible_size = v_det)
  expect_equal(crit(x0), expected)
})

test_that("the thresholded criterion only simulates metastases that can reach it", {
  model <- csd_large_model()
  x0 <- get_param_optim(model, optim_transform = TRUE)

  # 5,000 is above the ~4,200 metastases reaching 3 mm, below the ~11,600 in all.
  crit <- .csd_criteria_f(model, panel_width = 80, min_visible_size = diam2cell(3), max_births = 5000)
  expect_true(is.finite(crit(x0)))

  crit_all <- .csd_criteria_f(model, panel_width = 80, max_births = 5000)
  expect_gt(crit_all(x0), log(.Machine$double.xmax))
})

test_that("too many metastases give a penalty above any criterion, growing with the count", {
  model <- csd_large_model()
  x0 <- get_param_optim(model, optim_transform = TRUE)
  crit <- .csd_criteria_f(model, panel_width = 80, max_births = 100)

  # Optimised (alpha, log mu, gamma): mu = 1 then mu = 3, about three times
  # as many metastases.
  expect_equal(x0, c(0.03, 0, 0.1))
  x_more <- x0
  x_more[2] <- log(3)
  expect_gt(crit(x0), log(.Machine$double.xmax))
  expect_gt(crit(x_more), crit(x0))
})

test_that("fit_csd_fixed_t passes min_visible_size and detection to the criterion", {
  model <- csd_test_model()
  seen <- list()
  real_factory <- .csd_criteria_f
  local_mocked_bindings(.csd_criteria_f = function(self, panel_width, ...) {
    seen <<- list(...)
    real_factory(self, panel_width, ...)
  })
  p_detect <- function(V) rep(1, length(V))

  fit_csd_fixed_t(model, time = 365, min_visible_size = diam2cell(1), detection = p_detect,
                  opts = list(algorithm = "NLOPT_LN_SBPLX", maxeval = 2))

  expect_equal(seen$min_visible_size, diam2cell(1))
  expect_identical(seen$detection, p_detect)
})
