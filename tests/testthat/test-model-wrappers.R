# Tests for ModelObject-level with_resection() and with_dormancy() wrappers

# ============================================================================
# Tests for with_resection.ModelObject
# ============================================================================

test_that("with_resection.ModelObject allocates indices automatically for PT target", {
  model <- test_model_simple()
  initial_param_count <- length(model$parameters_value)

  # Apply resection to PT
  model_resected <- with_resection(model, target = "pt", t_resection_value = 100)

  # Should have added 1 parameter (t_resection)
  expect_equal(length(model_resected$parameters_value), initial_param_count + 1)
  expect_equal(model_resected$parameters_value[initial_param_count + 1], 100)

  # PT growth should have t_resection parameter
  pt_param_idx <- get_param_idx(model_resected$pt_growth)
  expect_true("t_resection" %in% names(pt_param_idx))
})

test_that("with_resection.ModelObject allocates indices automatically for meta target", {
  model <- test_model_simple()
  initial_param_count <- length(model$parameters_value)

  # Apply resection to meta
  model_resected <- with_resection(model, target = "meta", t_resection_value = 50)

  # Should have added 1 parameter (t_resection)
  expect_equal(length(model_resected$parameters_value), initial_param_count + 1)
  expect_equal(model_resected$parameters_value[initial_param_count + 1], 50)

  # Meta growth should have t_resection parameter
  meta_param_idx <- get_param_idx(model_resected$meta_growth)
  expect_true("t_resection" %in% names(meta_param_idx))
})

test_that("with_resection.ModelObject allocates separate indices for 'both' target", {
  model <- test_model_simple()
  initial_param_count <- length(model$parameters_value)

  # Apply resection to both PT and meta
  model_resected <- with_resection(model, target = "both", t_resection_value = 75)

  # Should have added 2 parameters (one for PT, one for meta)
  expect_equal(length(model_resected$parameters_value), initial_param_count + 2)
  expect_equal(model_resected$parameters_value[initial_param_count + 1], 75)
  expect_equal(model_resected$parameters_value[initial_param_count + 2], 75)

  # Both should have t_resection parameter
  pt_param_idx <- get_param_idx(model_resected$pt_growth)
  meta_param_idx <- get_param_idx(model_resected$meta_growth)
  expect_true("t_resection" %in% names(pt_param_idx))
  expect_true("t_resection" %in% names(meta_param_idx))

  # They should have different indices
  expect_false(pt_param_idx[["t_resection"]] == meta_param_idx[["t_resection"]])
})

test_that("with_resection.ModelObject handles partial resection correctly", {
  model <- test_model_simple()
  initial_param_count <- length(model$parameters_value)

  # Apply partial resection to PT
  model_resected <- with_resection(
    model,
    target = "pt",
    complete = FALSE,
    t_resection_value = 0,
    remaining_fraction_value = 0.3
  )

  # Should have added 2 parameters (t_resection + remaining_fraction)
  expect_equal(length(model_resected$parameters_value), initial_param_count + 2)
  expect_equal(model_resected$parameters_value[initial_param_count + 1], 0)
  expect_equal(model_resected$parameters_value[initial_param_count + 2], 0.3)

  # PT growth should have both parameters
  pt_param_idx <- get_param_idx(model_resected$pt_growth)
  expect_true("t_resection" %in% names(pt_param_idx))
  expect_true("remaining_fraction" %in% names(pt_param_idx))
})

test_that("with_resection.ModelObject accepts manual index specification", {
  model <- test_model_simple()

  # Extend parameters_value manually first
  model$parameters_value <- c(model$parameters_value, 100)
  target_idx <- length(model$parameters_value)

  # Use manual index
  model_resected <- with_resection(model, target = "pt", t_resection_idx = target_idx)

  # Should not have added new parameters
  expect_equal(length(model_resected$parameters_value), target_idx)

  # PT growth should reference the manual index
  pt_param_idx <- get_param_idx(model_resected$pt_growth)
  expect_equal(pt_param_idx[["t_resection"]], target_idx)
})

test_that("with_resection.ModelObject validates manual index doesn't exceed vector length", {
  model <- test_model_simple()
  param_count <- length(model$parameters_value)

  # Try to use index beyond current vector
  expect_error(
    with_resection(model, target = "pt", t_resection_idx = param_count + 10),
    "exceed current parameter vector length"
  )
})

test_that("with_resection.ModelObject validates target argument", {
  model <- test_model_simple()

  expect_error(
    with_resection(model, target = "invalid"),
    "should be one of"
  )
})

test_that("with_resection.ModelObject accepts named vector for t_resection_value", {
  model <- test_model_simple()
  initial_param_count <- length(model$parameters_value)

  # Apply resection with different values for PT and meta
  model_resected <- with_resection(model, target = "both", t_resection_value = c(pt = 0, meta = 100))

  # Should have added 2 parameters
  expect_equal(length(model_resected$parameters_value), initial_param_count + 2)

  # PT should have t_resection = 0, meta should have t_resection = 100
  pt_param_idx <- get_param_idx(model_resected$pt_growth)
  meta_param_idx <- get_param_idx(model_resected$meta_growth)
  expect_equal(model_resected$parameters_value[[pt_param_idx[["t_resection"]]]], 0)
  expect_equal(model_resected$parameters_value[[meta_param_idx[["t_resection"]]]], 100)
})

test_that("with_resection.ModelObject validates named vector", {
  model <- test_model_simple()

  # Should error if vector of length 2 is not named
  expect_error(
    with_resection(model, target = "both", t_resection_value = c(0, 100)),
    "named vector"
  )
})

# ============================================================================
# Tests for with_dormancy.ModelObject
# ============================================================================

test_that("with_dormancy.ModelObject allocates indices automatically for PT target", {
  model <- test_model_simple()
  initial_param_count <- length(model$parameters_value)

  # Apply dormancy to PT
  model_dormant <- with_dormancy(model, target = "pt", tau_value = 150)

  # Should have added 1 parameter (tau)
  expect_equal(length(model_dormant$parameters_value), initial_param_count + 1)
  expect_equal(model_dormant$parameters_value[initial_param_count + 1], 150)

  # PT growth should have tau parameter
  pt_param_idx <- get_param_idx(model_dormant$pt_growth)
  expect_true("tau" %in% names(pt_param_idx))
})

test_that("with_dormancy.ModelObject allocates indices automatically for meta target", {
  model <- test_model_simple()
  initial_param_count <- length(model$parameters_value)

  # Apply dormancy to meta
  model_dormant <- with_dormancy(model, target = "meta", tau_value = 200)

  # Should have added 1 parameter (tau)
  expect_equal(length(model_dormant$parameters_value), initial_param_count + 1)
  expect_equal(model_dormant$parameters_value[initial_param_count + 1], 200)

  # Meta growth should have tau parameter
  meta_param_idx <- get_param_idx(model_dormant$meta_growth)
  expect_true("tau" %in% names(meta_param_idx))
})

test_that("with_dormancy.ModelObject allocates separate indices for 'both' target by default", {
  model <- test_model_simple()
  initial_param_count <- length(model$parameters_value)

  # Apply dormancy to both PT and meta (not shared)
  model_dormant <- with_dormancy(model, target = "both", tau_value = 100)

  # Should have added 2 parameters (one for PT, one for meta)
  expect_equal(length(model_dormant$parameters_value), initial_param_count + 2)
  expect_equal(model_dormant$parameters_value[initial_param_count + 1], 100)
  expect_equal(model_dormant$parameters_value[initial_param_count + 2], 100)

  # Both should have tau parameter
  pt_param_idx <- get_param_idx(model_dormant$pt_growth)
  meta_param_idx <- get_param_idx(model_dormant$meta_growth)
  expect_true("tau" %in% names(pt_param_idx))
  expect_true("tau" %in% names(meta_param_idx))

  # They should have different indices
  expect_false(pt_param_idx[["tau"]] == meta_param_idx[["tau"]])
})

test_that("with_dormancy.ModelObject supports shared_tau option", {
  model <- test_model_simple()
  initial_param_count <- length(model$parameters_value)

  # Apply dormancy with shared tau
  model_dormant <- with_dormancy(model, target = "both", tau_value = 100, shared_tau = TRUE)

  # Should have added only 1 parameter (shared tau)
  expect_equal(length(model_dormant$parameters_value), initial_param_count + 1)
  expect_equal(model_dormant$parameters_value[initial_param_count + 1], 100)

  # Both should have tau parameter
  pt_param_idx <- get_param_idx(model_dormant$pt_growth)
  meta_param_idx <- get_param_idx(model_dormant$meta_growth)
  expect_true("tau" %in% names(pt_param_idx))
  expect_true("tau" %in% names(meta_param_idx))

  # They should reference the same index
  expect_equal(pt_param_idx[["tau"]], meta_param_idx[["tau"]])

  # Meta's tau should be marked as SHARED
  meta_params <- get_parameters(model_dormant$meta_growth)
  meta_type <- get_param_type(meta_params)
  meta_status <- get_param_status(meta_params)
  expect_equal(meta_type[["tau"]], PARAM_TYPE_SHARED)
  expect_true(is.na(meta_status[["tau"]]))
})

test_that("with_dormancy.ModelObject validates shared_tau usage", {
  model <- test_model_simple()

  expect_error(
    with_dormancy(model, target = "pt", shared_tau = TRUE),
    "shared_tau.*both"
  )
})

test_that("with_dormancy.ModelObject accepts named vector for tau_value", {
  model <- test_model_simple()
  initial_param_count <- length(model$parameters_value)

  # Apply dormancy with different values for PT and meta
  model_dormant <- with_dormancy(model, target = "both", tau_value = c(pt = 100, meta = 200))

  # Should have added 2 parameters
  expect_equal(length(model_dormant$parameters_value), initial_param_count + 2)

  # PT should have tau = 100, meta should have tau = 200
  pt_param_idx <- get_param_idx(model_dormant$pt_growth)
  meta_param_idx <- get_param_idx(model_dormant$meta_growth)
  expect_equal(model_dormant$parameters_value[[pt_param_idx[["tau"]]]], 100)
  expect_equal(model_dormant$parameters_value[[meta_param_idx[["tau"]]]], 200)
})

test_that("with_dormancy.ModelObject validates named vector", {
  model <- test_model_simple()

  # Should error if vector of length 2 is not named
  expect_error(
    with_dormancy(model, target = "both", tau_value = c(100, 200)),
    "named vector"
  )
})

test_that("with_dormancy.ModelObject accepts manual index specification", {
  model <- test_model_simple()

  # Extend parameters_value manually first
  model$parameters_value <- c(model$parameters_value, 150)
  target_idx <- length(model$parameters_value)

  # Use manual index
  model_dormant <- with_dormancy(model, target = "pt", tau_idx = target_idx)

  # Should not have added new parameters
  expect_equal(length(model_dormant$parameters_value), target_idx)

  # PT growth should reference the manual index
  pt_param_idx <- get_param_idx(model_dormant$pt_growth)
  expect_equal(pt_param_idx[["tau"]], target_idx)
})

# ============================================================================
# Tests for pipe chaining
# ============================================================================

test_that("wrappers can be chained with pipe operator", {
  model <- test_model_simple() %>%
    with_resection(target = "pt", t_resection_value = 0) %>%
    with_dormancy(target = "meta", tau_value = 150)

  # Should have PT resection and meta dormancy
  pt_param_idx <- get_param_idx(model$pt_growth)
  meta_param_idx <- get_param_idx(model$meta_growth)
  expect_true("t_resection" %in% names(pt_param_idx))
  expect_true("tau" %in% names(meta_param_idx))

  # Should have correct parameter count (original + 1 for resection + 1 for dormancy)
  # Model_Gompertz has 3 parameters: alpha, mu, K
  expect_equal(length(model$parameters_value), 5)
})

test_that("multiple wrappers can be applied to same target", {
  model <- test_model_simple() %>%
    with_resection(target = "both", t_resection_value = 0) %>%
    with_dormancy(target = "both", tau_value = 100, shared_tau = TRUE)

  # Both PT and meta should have both wrappers
  pt_param_idx <- get_param_idx(model$pt_growth)
  meta_param_idx <- get_param_idx(model$meta_growth)
  expect_true("t_resection" %in% names(pt_param_idx))
  expect_true("tau" %in% names(pt_param_idx))
  expect_true("t_resection" %in% names(meta_param_idx))
  expect_true("tau" %in% names(meta_param_idx))

  # Parameter count: original (3) + pt resection (1) + meta resection (1) + shared tau (1) = 6
  expect_equal(length(model$parameters_value), 6)
})

# ============================================================================
# Tests for GrowthPT and GrowthMeta delegation
# ============================================================================

test_that("with_resection.GrowthPT delegates to GrowthSubModel method", {
  pt_growth <- test_pt_model_gompertz_alpha_K()

  # Apply resection
  pt_resected <- with_resection(pt_growth, t_resection_idx = 3)

  # Should have resection parameter
  param_idx <- get_param_idx(pt_resected)
  expect_true("t_resection" %in% names(param_idx))
  expect_equal(param_idx[["t_resection"]], 3)
})

test_that("with_resection.GrowthMeta delegates to GrowthSubModel method", {
  meta_growth <- test_meta_model_gompertz_alpha_K()

  # Apply resection
  meta_resected <- with_resection(meta_growth, t_resection_idx = 3)

  # Should have resection parameter
  param_idx <- get_param_idx(meta_resected)
  expect_true("t_resection" %in% names(param_idx))
  expect_equal(param_idx[["t_resection"]], 3)
})

test_that("with_dormancy.GrowthPT delegates to GrowthSubModel method", {
  pt_growth <- test_pt_model_gompertz_alpha_K()

  # Apply dormancy
  pt_dormant <- with_dormancy(pt_growth, tau_idx = 3)

  # Should have tau parameter
  param_idx <- get_param_idx(pt_dormant)
  expect_true("tau" %in% names(param_idx))
  expect_equal(param_idx[["tau"]], 3)
})

test_that("with_dormancy.GrowthMeta delegates to GrowthSubModel method", {
  meta_growth <- test_meta_model_gompertz_alpha_K()

  # Apply dormancy
  meta_dormant <- with_dormancy(meta_growth, tau_idx = 3)

  # Should have tau parameter
  param_idx <- get_param_idx(meta_dormant)
  expect_true("tau" %in% names(param_idx))
  expect_equal(param_idx[["tau"]], 3)
})

# ============================================================================
# Integration tests - verify wrapped models work correctly
# ============================================================================

test_that("wrapped ModelObject parameters can be set", {
  model <- test_model_simple() %>%
    with_resection(target = "pt", t_resection_value = 0)

  # Should be able to set the new parameter
  expect_no_error({
    model <- set_param(model, pt = c(t_resection = 100))
  })

  # Verify the parameter was set
  pt_param_idx <- get_param_idx(model$pt_growth)
  expect_equal(model$parameters_value[[pt_param_idx[["t_resection"]]]], 100)
})
