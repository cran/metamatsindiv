# Tests for ModelObject setter methods

# --- set_param Tests ---

test_that("set_param updates PT parameter values", {
  model <- test_model_simple()
  original_alpha <- model$parameters_value[1]

  model <- set_param(model, pt = c(alpha = 0.005))

  expect_equal(model$parameters_value[1], 0.005)
  expect_false(model$parameters_value[1] == original_alpha)
})

test_that("set_param updates meta parameter values", {
  # For model_simple, alpha is shared, so we need a model with owned meta params
  model <- test_model_dormancy()

  model <- set_param(model, meta = c(tau = 200))

  expect_equal(model$parameters_value[3], 200)  # tau is at index 3
})

test_that("set_param updates dissemination parameter values", {
  model <- test_model_simple()
  original_mu <- model$parameters_value[3]

  model <- set_param(model, dissemination = c(mu = 1e-10))

  expect_equal(model$parameters_value[3], 1e-10)
  expect_false(model$parameters_value[3] == original_mu)
})

test_that("set_param errors when no arguments provided", {
  model <- test_model_simple()

  expect_error(
    set_param(model),
    class = "err_api_missing_arg"
  )
})

test_that("set_param errors for non-modifiable parameters", {
  model <- test_model_simple()

  # Try to modify shared parameter through meta (should fail)
  expect_error(
    set_param(model, meta = c(alpha = 0.005)),
    class = "err_api_param_not_modifiable"
  )
})

test_that("set_param errors for non-existent parameters", {
  model <- test_model_simple()

  expect_error(
    set_param(model, pt = c(nonexistent = 0.001)),
    class = "err_api_param_not_modifiable"
  )
})

# --- set_param_optim Tests ---

test_that("set_param_optim changes PT parameter optimization status", {
  model <- test_model_simple()

  # K is at index 2 and is FIXED
  expect_equal(model$pt_growth$parameters$status["K"], c(K = PARAM_STATUS_FIXED))

  model <- set_param_optim(model, pt = c(K = "optim"))

  expect_equal(model$pt_growth$parameters$status["K"], c(K = PARAM_STATUS_OPTIM))
})

test_that("set_param_optim changes dissemination parameter optimization status", {
  model <- test_model_simple()

  # mu is OPTIM_LOG
  expect_equal(model$dissemination$parameters$status["mu"], c(mu = PARAM_STATUS_OPTIM_LOG))

  model <- set_param_optim(model, dissemination = c(mu = "fixed"))

  expect_equal(model$dissemination$parameters$status["mu"], c(mu = PARAM_STATUS_FIXED))
})

test_that("set_param_optim errors when no arguments provided", {
  model <- test_model_simple()

  expect_error(
    set_param_optim(model),
    class = "err_api_missing_arg"
  )
})

# --- set_param_bounds Tests ---

test_that("set_param_bounds updates PT parameter bounds", {
  model <- test_model_simple()

  model <- set_param_bounds(model, pt = list(alpha = c(0.001, 0.08)))

  bounds <- get_param_bounds(model$pt_growth)
  expect_equal(bounds$lower["alpha"], c(alpha = 0.001))
  expect_equal(bounds$upper["alpha"], c(alpha = 0.08))
})

test_that("set_param_bounds updates dissemination bounds", {
  model <- test_model_simple()

  model <- set_param_bounds(model, dissemination = list(mu = c(1e-15, 1e-5)))

  bounds <- get_param_bounds(model$dissemination)
  expect_equal(bounds$lower["mu"], c(mu = 1e-15))
  expect_equal(bounds$upper["mu"], c(mu = 1e-5))
})

test_that("set_param_bounds errors when no arguments provided", {
  model <- test_model_simple()

  expect_error(
    set_param_bounds(model),
    class = "err_api_missing_arg"
  )
})

test_that("set_param_bounds checks parameters are in bounds after setting", {
  model <- test_model_simple()
  # Current mu value is 5e-11

  # Setting bounds that exclude current value should error
  expect_error(
    set_param_bounds(model, dissemination = list(mu = c(1e-5, 1e-3))),  # min 1e-5 > 5e-11
    class = "err_param_out_of_bounds"
  )
})

# --- .set_param_value Tests ---

test_that(".set_param_value updates entire parameter vector", {
  model <- test_model_simple()
  new_params <- c(0.005, 1e11, 1e-10)

  model <- .set_param_value(model, new_params)

  expect_equal(model$parameters_value, new_params)
})

test_that(".set_param_value rejects wrong length vector", {
  model <- test_model_simple()

  expect_error(
    .set_param_value(model, c(0.005, 1e11)),  # wrong length
    class = "err_validation"
  )
})

test_that(".set_param_value checks bounds after setting", {
  model <- test_model_simple()

  # Set bounds first
  model <- set_param_bounds(model, pt = list(alpha = c(0.001, 0.08)))

  # Now try to set param outside bounds
  expect_error(
    .set_param_value(model, c(0.1, 1e12, 5e-11)),  # alpha=0.1 > 0.01
    class = "err_param_out_of_bounds"
  )
})

# --- .set_param_optim_value Tests ---

test_that(".set_param_optim_value updates optimizable parameters", {
  model <- test_model_simple()

  # Get current optim indices
  idx_optim <- get_idx_optim(model)
  n_optim <- length(idx_optim)

  # Create new values (same length as optim params)
  new_optim_values <- rep(0.001, n_optim)

  # optim_untransform = FALSE: values are stored as given, without exp() on log-scale parameters.
  model <- .set_param_optim_value(model, new_optim_values, optim_untransform = FALSE)

  expect_equal(model$parameters_value[idx_optim], new_optim_values)
})

test_that(".set_param_optim_value applies exp transformation for log params", {
  model <- test_model_simple()

  # mu is OPTIM_LOG
  idx_optim <- get_idx_optim(model)
  idx_log <- get_idx_optim_log(model)

  # Set log values (these will be exp-transformed)
  log_values <- log(c(0.003, 5e-11))  # log of alpha, mu
  model <- .set_param_optim_value(model, log_values, optim_untransform = TRUE, .check_values = FALSE)

  # mu should have been exp-transformed
  expect_equal(model$parameters_value[idx_log], exp(log_values[idx_optim %in% idx_log]), tolerance = 1e-10)
})

test_that(".set_param_optim_value rejects wrong length vector", {
  model <- test_model_simple()

  expect_error(
    .set_param_optim_value(model, c(0.001)),  # wrong length
    class = "err_validation"
  )
})

# --- set_data Tests ---

test_that("set_data updates tumor data on model", {
  model <- test_model_simple()
  new_tumor <- tibble::tibble(
    tumor_id = c(0L, 1L),
    time = c(0, 365),
    value = diam2cell(c(20, 5))
  )

  model <- set_data(model, tumor = new_tumor)

  expect_equal(nrow(model$data$tumor_data), 2)
})

test_that("set_data updates tte data on model", {
  model <- test_model_simple()
  new_tte <- tibble::tibble(
    event_id = 1,
    time = 500,
    event = 1
  )

  model <- set_data(model, tte = new_tte)

  expect_equal(nrow(model$data$tte_data), 1)
})

test_that("set_data updates both tumor and tte data", {
  model <- test_model_simple()
  new_tumor <- test_combined_tumor_data()
  new_tte <- test_tte_data()

  model <- set_data(model, tumor = new_tumor, tte = new_tte)

  expect_true(nrow(model$data$tumor_data) > 1)
  expect_true(nrow(model$data$tte_data) > 0)
})

test_that("set_data errors when neither tumor nor tte provided", {
  model <- test_model_simple()

  expect_error(
    set_data(model),
    class = "err_data_missing_arg"
  )
})

# --- set_data_tumor Tests ---

test_that("set_data_tumor updates tumor data on model", {
  model <- test_model_simple()
  new_tumor <- test_combined_tumor_data()

  model <- set_data_tumor(model, new_tumor)

  expect_equal(nrow(model$data$tumor_data), nrow(new_tumor))
})

# --- set_data_tte Tests ---

test_that("set_data_tte updates TTE data on model", {
  model <- test_model_simple()
  new_tte <- test_tte_data()

  model <- set_data_tte(model, new_tte)

  expect_equal(nrow(model$data$tte_data), nrow(new_tte))
})
