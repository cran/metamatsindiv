# Tests for ModelObject getter methods

# --- get_idx_* Tests ---

test_that("get_idx_pt returns PT parameter indices", {
  model <- test_model_simple()

  idx <- get_idx_pt(model)

  expect_type(idx, "double")
  expect_true(all(idx > 0))
})

test_that("get_idx_meta returns meta parameter indices", {
  model <- test_model_simple()

  idx <- get_idx_meta(model)

  expect_type(idx, "double")
  expect_true(all(idx > 0))
})

test_that("get_idx_dissemination returns dissemination parameter indices", {
  model <- test_model_simple()

  idx <- get_idx_dissemination(model)

  expect_type(idx, "double")
  expect_true(all(idx > 0))
})

test_that("get_idx_optim returns unique optimizable indices", {
  model <- test_model_simple()

  idx <- get_idx_optim(model)

  expect_type(idx, "double")
  # Should have no duplicates
  expect_equal(length(idx), length(unique(idx)))
})

test_that("get_idx_optim_log returns log-scale optimizable indices", {
  model <- test_model_simple()

  idx <- get_idx_optim_log(model)

  expect_type(idx, "double")
  # mu is OPTIM_LOG in Model_Gompertz
  expect_true(3 %in% idx)  # mu is at index 3
})

# --- get_param_value Tests ---

test_that("get_param_value returns correct value for PT parameter", {
  model <- test_model_simple()

  alpha_val <- get_param_value(model, "alpha")

  expect_equal(alpha_val, model$parameters_value[1], ignore_attr = TRUE)
})

test_that("get_param_value returns correct value for dissemination parameter", {
  model <- test_model_simple()

  mu_val <- get_param_value(model, "mu")

  expect_equal(mu_val, model$parameters_value[3], ignore_attr = TRUE)
})

test_that("get_param_value errors for non-existent parameter", {
  model <- test_model_simple()

  expect_error(
    get_param_value(model, "nonexistent"),
    class = "err_param_not_found"
  )
})

# --- get_param_growth_pt Tests ---

test_that("get_param_growth_pt returns named vector", {
  model <- test_model_simple()

  params <- get_param_growth_pt(model)

  expect_type(params, "double")
  expect_true("alpha" %in% names(params))
  expect_true("K" %in% names(params))
})

test_that("get_param_growth_pt values match model parameters", {
  model <- test_model_simple()

  params <- get_param_growth_pt(model)
  idx_pt <- get_idx_pt(model)

  expect_equal(unname(params), model$parameters_value[idx_pt])
})

# --- get_param_growth_meta Tests ---

test_that("get_param_growth_meta handles dormancy parameters", {
  model <- test_model_dormancy()

  params <- get_param_growth_meta(model)

  expect_true("tau" %in% names(params))
})

# --- get_param_dissemination Tests ---

test_that("get_param_dissemination returns named vector", {
  model <- test_model_simple()

  params <- get_param_dissemination(model)

  expect_type(params, "double")
  expect_true("mu" %in% names(params))
})

test_that("get_param_dissemination handles gamma model", {
  model <- test_model_dormancy()

  params <- get_param_dissemination(model)

  expect_true("mu" %in% names(params))
  expect_true("gamma" %in% names(params))
})

# --- get_param_optim Tests ---

test_that("get_param_optim returns optimizable parameter values", {
  model <- test_model_simple()

  optim_params <- get_param_optim(model)
  idx_optim <- get_idx_optim(model)

  expect_length(optim_params, length(idx_optim))
  expect_equal(optim_params, model$parameters_value[idx_optim])
})

test_that("get_param_optim with optim_transform applies log", {
  model <- test_model_simple()

  optim_params <- get_param_optim(model, optim_transform = FALSE)
  optim_params_log <- get_param_optim(model, optim_transform = TRUE)

  # The log params should be different (log transformed)
  idx_log <- get_idx_optim_log(model)
  idx_optim <- get_idx_optim(model)

  # mu is log-optimized
  mu_idx_in_optim <- which(idx_optim == 3)  # mu is at param index 3
  if (length(mu_idx_in_optim) > 0) {
    expect_equal(optim_params_log[mu_idx_in_optim], log(optim_params[mu_idx_in_optim]))
  }
})

# --- get_param_bounds Tests ---

test_that("get_param_bounds returns bounds for optimizable parameters", {
  model <- test_model_simple()
  model <- set_param_bounds(model, pt = list(alpha = c(0.001, 0.08)))

  bounds <- get_param_bounds(model)

  expect_true("lower" %in% names(bounds))
  expect_true("upper" %in% names(bounds))
  expect_true("idx" %in% names(bounds))
})

test_that("get_param_bounds with optim_transform applies log to bounds", {
  model <- test_model_simple()
  model <- set_param_bounds(model, dissemination = list(mu = c(1e-15, 1e-5)))

  bounds <- get_param_bounds(model, optim_transform = FALSE)
  bounds_log <- get_param_bounds(model, optim_transform = TRUE)

  # mu is OPTIM_LOG, so its bounds should be log-transformed
  idx_optim <- get_idx_optim(model)
  mu_pos <- which(names(bounds$lower) == "3")  # mu is at index 3

  if (length(mu_pos) > 0) {
    expect_equal(bounds_log$lower[mu_pos], log(bounds$lower[mu_pos]))
    expect_equal(bounds_log$upper[mu_pos], log(bounds$upper[mu_pos]))
  }
})

# --- get_size_diag Tests ---

test_that("get_size_diag returns PT size at diagnosis", {
  model <- test_model_simple()

  size_diag <- get_size_diag(model)

  expect_type(size_diag, "double")
  expect_gt(size_diag, 0)
})

test_that("get_size_diag errors without PT at diagnosis", {
  model <- test_model_simple(with_data = FALSE)

  expect_error(
    get_size_diag(model),
    class = "err_data_size_diag"
  )
})

# --- get_t_diag Tests ---

test_that("get_t_diag returns diagnosis time", {
  model <- test_model_simple()

  t_diag <- get_t_diag(model)

  expect_type(t_diag, "double")
  # t_diag should be the time for PT to grow to diagnosis size
  expect_gt(t_diag, 0)
})

# --- get_data Tests ---

test_that("get_data returns the DataIndiv object of the model", {
  model <- test_model_simple()

  data <- get_data(model)

  expect_s3_class(data, "DataIndiv")
  expect_identical(data, model$data)
  expect_equal(get_data_tumor(data), get_data_tumor(model))
})

# --- get_data_tumor Tests ---

test_that("get_data_tumor returns tumor data tibble", {
  model <- test_model_simple()

  tumor_data <- get_data_tumor(model)

  expect_true(tibble::is_tibble(tumor_data))
  expect_true("tumor_id" %in% colnames(tumor_data))
  expect_true("time" %in% colnames(tumor_data))
  expect_true("value" %in% colnames(tumor_data))
})

test_that("get_data_tumor returns empty tibble for model without data", {
  model <- test_model_simple(with_data = FALSE)

  tumor_data <- get_data_tumor(model)

  expect_equal(nrow(tumor_data), 0)
})

# --- get_data_tte Tests ---

test_that("get_data_tte returns TTE data tibble", {
  model <- test_model_simple()
  model <- set_data_tte(model, test_tte_data())

  tte_data <- get_data_tte(model)

  expect_true(tibble::is_tibble(tte_data))
})

test_that("get_data_tte returns empty tibble when no TTE data", {
  model <- test_model_simple()

  tte_data <- get_data_tte(model)

  expect_equal(nrow(tte_data), 0)
})

# --- .minimal_tumor_data / .minimal_pt_data Tests ---

test_that(".minimal_pt_data passes for model with PT data", {
  model <- test_model_simple()

  expect_true(.minimal_pt_data(model))
})

test_that(".minimal_pt_data errors for model without PT at diagnosis", {
  model <- test_model_simple(with_data = FALSE)

  expect_error(
    .minimal_pt_data(model),
    class = "err_data_missing_pt"
  )
})

# --- get_*_model Tests ---

test_that("get_pt_model returns GrowthPT", {
  model <- test_model_simple()

  pt_model <- get_pt_model(model)

  expect_s3_class(pt_model, "GrowthPT")
})

test_that("get_meta_model returns GrowthMeta", {
  model <- test_model_simple()

  meta_model <- get_meta_model(model)

  expect_s3_class(meta_model, "GrowthMeta")
})

test_that("get_diss_model returns DissFunction", {
  model <- test_model_simple()

  diss_model <- get_diss_model(model)

  expect_s3_class(diss_model, "DissFunction")
})

# --- supports_direct_integration Tests ---

test_that("supports_direct_integration returns TRUE for all predefined models", {
  expect_true(supports_direct_integration(test_model_simple()))
  expect_true(supports_direct_integration(test_model_exponential()))
  expect_true(supports_direct_integration(test_model_dormancy()))
})

# --- compute_metastasis_count Tests ---

test_that("compute_metastasis_count returns numeric vector", {
  model <- test_model_simple()

  time_grid <- seq(100, 1000, by = 100)
  N <- compute_metastasis_count(model, time_grid, panel_width = 10)

  expect_type(N, "double")
  expect_length(N, length(time_grid))
})

test_that("compute_metastasis_count returns non-decreasing values", {
  model <- test_model_simple()

  time_grid <- seq(100, 5000, by = 100)
  N <- compute_metastasis_count(model, time_grid, panel_width = 10)

  # N(t) should be non-decreasing
  expect_true(all(diff(N) >= -1e-10))  # small tolerance for numerical
})

test_that("compute_metastasis_count increases with time", {
  model <- test_model_simple()

  N_early <- compute_metastasis_count(model, 1000, panel_width = 10)
  N_late <- compute_metastasis_count(model, 5000, panel_width = 10)

  expect_lt(N_early, N_late)
})

test_that("get_param_names() names the parameter vector, in order", {
  model <- Model_Gompertz_power_law(alpha = 0.01, mu = 1e-3, gamma = 0.5, t_resection = 0, meta_pause = c(0, 130))
  expect_equal(get_param_names(model), c("alpha", "K", "t_resection", "mu", "gamma", "pause_start", "pause_end"))

  model <- Model_Gompertz(alpha = 0.003, mu = 5e-11)
  expect_equal(get_param_names(model), c("alpha", "K", "mu"))
  expect_length(get_param_names(model), length(model$parameters_value))
})
