# Tests for predefined model collection

# --- Model_Gompertz Tests ---

test_that("Model_Gompertz creates valid model", {
  model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12)

  expect_s3_class(model, "ModelObject")
  expect_equal(model$name, "Gompertz model with proportional dissemination")
})

test_that("Model_Gompertz has correct parameters", {
  model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12)

  # Check parameter values
  expect_equal(model$parameters_value[1], 0.003)  # alpha
  expect_equal(model$parameters_value[2], 1e12)   # K
  expect_equal(model$parameters_value[3], 5e-11)  # mu
})

test_that("Model_Gompertz uses Gompertz growth", {
  model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12)

  pt <- get_pt_model(model)
  expect_equal(pt$name, "Gompertz growth (alpha, K)")
})

test_that("Model_Gompertz uses proportional dissemination", {
  model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12)

  diss <- get_diss_model(model)
  expect_equal(diss$name, "Proportional dissemination")
})

test_that("Model_Gompertz accepts data", {
  data <- test_data_indiv_pt()
  model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12, data = data)

  expect_equal(nrow(get_data_tumor(model)), 1)
})

test_that("Model_Gompertz accepts custom name", {
  model <- Model_Gompertz(
    alpha = 0.003, mu = 5e-11, K = 1e12,
    name = "My Custom Model"
  )

  expect_equal(model$name, "My Custom Model")
})

# --- Model_Exponential Tests ---

test_that("Model_Exponential creates valid model", {
  model <- Model_Exponential(V0 = 1, alpha = 0.01, mu = 1e-11)

  expect_s3_class(model, "ModelObject")
  expect_equal(model$name, "Exponential model")
})

test_that("Model_Exponential has correct parameters", {
  model <- Model_Exponential(V0 = 1, alpha = 0.01, mu = 1e-11)

  expect_equal(model$parameters_value[1], 1)      # V0
  expect_equal(model$parameters_value[2], 0.01)   # alpha
  expect_equal(model$parameters_value[3], 1e-11)  # mu
})

test_that("Model_Exponential uses exponential growth", {
  model <- Model_Exponential(V0 = 1, alpha = 0.01, mu = 1e-11)

  pt <- get_pt_model(model)
  expect_equal(pt$name, "Exponential growth")
})

# --- Model_Gompertz_dormancy Tests ---

test_that("Model_Gompertz_dormancy has tau parameter", {
  model <- Model_Gompertz_dormancy(
    alpha = 0.003, mu = 1e-11, tau = 100, gamma = 0.67, K = 1e12
  )

  meta <- get_meta_model(model)
  expect_true("tau" %in% meta$parameters$names)
})

test_that("Model_Gompertz_dormancy has gamma parameter", {
  model <- Model_Gompertz_dormancy(
    alpha = 0.003, mu = 1e-11, tau = 100, gamma = 0.67, K = 1e12
  )

  diss <- get_diss_model(model)
  expect_true("gamma" %in% diss$parameters$names)
})

test_that("Model_Gompertz_dormancy uses power-law dissemination", {
  model <- Model_Gompertz_dormancy(
    alpha = 0.003, mu = 1e-11, tau = 100, gamma = 0.67, K = 1e12
  )

  diss <- get_diss_model(model)
  expect_match(diss$name, "Power-law")
})

# --- Model_Gompertz_resection Tests ---

test_that("Model_Gompertz_resection creates valid model with data", {
  data <- test_data_indiv_pt()
  model <- Model_Gompertz_resection(
    alpha = 0.003, mu = 1e-11, gamma = 0.67, K = 1e12, data = data
  )

  expect_s3_class(model, "ModelObject")
})

test_that("Model_Gompertz_resection requires data", {
  expect_error(
    Model_Gompertz_resection(
      alpha = 0.003, mu = 1e-11, gamma = 0.67, K = 1e12, data = NULL
    ),
    class = "err_invalid_arg"
  )
})

# --- Model_Gompertz_partial_resection Tests ---

test_that("Model_Gompertz_partial_resection stores remaining_fraction value", {
  data <- test_data_indiv_pt()
  model <- Model_Gompertz_partial_resection(
    alpha = 0.003, mu = 1e-11, gamma = 0.67,
    remaining_fraction = 0.5, K = 1e12, data = data
  )

  # remaining_fraction should be stored in parameter vector
  expect_true(0.5 %in% model$parameters_value)
})

# --- Resection Behavior Tests ---

# Helper: compute theoretical t_diag for Gompertz model
# Gompertz growth: V(t) = exp(alpha * (1 - exp(-beta * t)) / beta)
# Time to reach size V: t(V) = -log(1 - beta * log(V) / alpha) / beta
# With beta = alpha / log(K)
compute_theoretical_t_diag <- function(alpha, K, size_diag) {
  beta <- alpha / log(K)
  -log(1 - beta * log(size_diag) / alpha) / beta
}

# Helper: compute theoretical Gompertz growth
compute_theoretical_growth <- function(alpha, K, t) {
  beta <- alpha / log(K)
  exp(alpha * (1 - exp(-beta * t)) / beta)
}

test_that("Model_Gompertz_resection: PT growth matches theory before resection", {
  alpha <- 0.003
  K <- 1e12

  model <- test_model_resection()
  t_diag <- get_t_diag(model)

  # Test at several times before resection
  test_times <- c(1000, 2000, 3000, t_diag - 100, t_diag - 1)


  for (t in test_times) {
    actual_growth <- growth(model, t, birth_time = 0, t_diag = t_diag, type = "PT")
    expected_growth <- compute_theoretical_growth(alpha, K, t)
    expect_equal(actual_growth, expected_growth, tolerance = 1e-6,
                 label = paste("growth at t =", t))
  }
})

test_that("Model_Gompertz_resection: PT growth is zero after resection", {
  model <- test_model_resection()
  t_diag <- get_t_diag(model)

  # Growth after resection should be exactly zero
  # t_resection = 0 means resection at clinical time 0, which is t_diag
  expect_equal(growth(model, t_diag + 1, birth_time = 0, t_diag = t_diag, type = "PT"), 0)
  expect_equal(growth(model, t_diag + 100, birth_time = 0, t_diag = t_diag, type = "PT"), 0)
  expect_equal(growth(model, t_diag + 1000, birth_time = 0, t_diag = t_diag, type = "PT"), 0)
})

test_that("Model_Gompertz_partial_resection computes t_diag correctly", {
  alpha <- 0.003
  K <- 1e12
  size_diag <- diam2cell(15)

  model <- test_model_partial_resection(remaining_fraction = 0.5)
  t_diag <- get_t_diag(model)

  # t_diag should be the same as for full resection (computed before resection)
  expected_t_diag <- compute_theoretical_t_diag(alpha, K, size_diag)

  expect_equal(t_diag, expected_t_diag, tolerance = 1e-6)
})

test_that("Model_Gompertz_partial_resection: PT growth after resection matches theory", {
  alpha <- 0.003
  K <- 1e12
  remaining_fraction <- 0.5

  model <- test_model_partial_resection(remaining_fraction = remaining_fraction)
  t_diag <- get_t_diag(model)

  # Volume at diagnosis (just before resection)
  volume_at_diag <- compute_theoretical_growth(alpha, K, t_diag)

  # After partial resection, diameter is multiplied by remaining_fraction
  # new_volume = diam2cell(cell2diam(volume_at_diag) * remaining_fraction)
  expected_volume_after <- diam2cell(cell2diam(volume_at_diag) * remaining_fraction)

  # Growth after resection should equal this reduced volume
  actual_growth_after <- growth(model, t_diag + 1, birth_time = 0, t_diag = t_diag, type = "PT")

  expect_equal(actual_growth_after, expected_volume_after, tolerance = 1e-6)
})

test_that("Model_Gompertz_partial_resection: remaining_fraction = 1 keeps the PT at its size at resection", {
  alpha <- 0.003
  K <- 1e12

  model <- test_model_partial_resection(remaining_fraction = 1)
  t_diag <- get_t_diag(model)

  volume_at_diag <- compute_theoretical_growth(alpha, K, t_diag)
  actual_growth_after <- growth(model, t_diag + c(1, 100), birth_time = 0, t_diag = t_diag, type = "PT")

  expect_equal(actual_growth_after, rep(volume_at_diag, 2), tolerance = 1e-6)
})

test_that("Model_Gompertz_partial_resection: remaining_fraction affects reduction correctly", {
  alpha <- 0.003
  K <- 1e12

  # Test with different remaining fractions
  for (rf in c(0.25, 0.5, 0.75)) {
    model <- test_model_partial_resection(remaining_fraction = rf)
    t_diag <- get_t_diag(model)

    volume_at_diag <- compute_theoretical_growth(alpha, K, t_diag)
    expected_volume_after <- diam2cell(cell2diam(volume_at_diag) * rf)

    actual_growth_after <- growth(model, t_diag + 1, birth_time = 0, t_diag = t_diag, type = "PT")

    expect_equal(actual_growth_after, expected_volume_after, tolerance = 1e-6,
                 label = paste("remaining_fraction =", rf))
  }
})

test_that("Resection models: t_diag sentinel value (-1) breaks circular dependency",
{
  # get_t_diag() calls time_to_growth() with t_diag = -1 as sentinel; the C++ code then skips the resection cap

  alpha <- 0.003
  K <- 1e12
  size_diag <- diam2cell(15)

  model <- test_model_resection()
  t_diag <- get_t_diag(model)

  # t_diag must be the theoretical value, not 0 (age at resection is 0 when t_resection = 0 and t_diag defaults to 0)
  expected_t_diag <- compute_theoretical_t_diag(alpha, K, size_diag)

  expect_equal(t_diag, expected_t_diag, tolerance = 1e-6)

  # Verify it's definitely not 0

  expect_true(t_diag > 1000)  # Tumor takes time to grow to 15mm
})

# --- Meta Birth Times Tests ---

test_that("Birth times are within expected range", {
  model <- test_model_simple()

  birth_times <- meta_birth_times(model, t_max = 5000, panel_width = 10)

  if (length(birth_times) > 0) {
    expect_true(all(birth_times > 0))
    expect_true(all(birth_times <= 5000))
  }
})

# --- Resection Model N Behavior Tests ---

# Helper: compute theoretical N at diagnosis for Gompertz + power-law dissemination
# N(t_diag) = integral from 0 to t_diag of mu * V(s)^gamma ds
# where V(s) = exp(alpha * (1 - exp(-beta * s)) / beta) with beta = alpha / log(K)
compute_theoretical_N_at_diagnosis <- function(alpha, K, mu, gamma, t_diag, dt = 1) {
  beta <- alpha / log(K)

  # Numerical integration using trapezoidal rule
  times <- seq(0, t_diag, by = dt)
  V <- exp(alpha * (1 - exp(-beta * times)) / beta)
  diss_rate <- mu * V^gamma

  # Trapezoidal integration
  N <- sum((diss_rate[-1] + diss_rate[-length(diss_rate)]) / 2 * dt)
  return(N)
}

test_that("Model_Gompertz_resection: N at diagnosis matches theoretical value", {
  # Model parameters (from helper-models.R: test_model_resection)
  alpha <- 0.003
  K <- 1e12
  mu <- 1e-11
  gamma <- 0.67
  size_diag <- diam2cell(15)  # 15mm tumor

  model <- test_model_resection()
  t_diag <- get_t_diag(model)

  # Compute theoretical N at diagnosis
  expected_N <- compute_theoretical_N_at_diagnosis(alpha, K, mu, gamma, t_diag, dt = 2)

  # Compute actual N at diagnosis
  actual_N <- as.numeric(compute_metastasis_count(model, c(0), panel_width = 2))

  # Allow 1% relative tolerance for numerical integration differences
  expect_equal(actual_N, expected_N, tolerance = 0.01)
})

test_that("Model_Gompertz_resection: N plateaus after resection", {
  # After resection, no new metas should be produced because PT is removed
  # Theoretical: N(t) = N(t_diag) for all t > 0 (clinical time)
  model <- test_model_resection()

  # Compute N at diagnosis and post-diagnosis times
  time_grid <- c(0, 100, 500, 1000)
  N <- compute_metastasis_count(model, time_grid, panel_width = 2)

  # N should plateau after diagnosis (allowing small numerical tolerance)
  # The change from t=0 to t=100 might be non-zero due to trapezoidal integration
  # at the boundary, but subsequent changes should be zero
  N_changes <- diff(N)

  # All changes after the first step should be effectively zero
  expect_true(all(abs(N_changes[-1]) < 1e-10),
              label = "N should plateau after resection")

  # The final N should equal N at diagnosis (within tolerance)
  expect_equal(N[4], N[1], tolerance = 0.001)
})

test_that("Model_Gompertz_resection: N grows before diagnosis", {
  # N should increase as we approach diagnosis from earlier times
  # Theoretical: N(t) is monotonically increasing for t < 0 (clinical time)
  model <- test_model_resection()

  # Compute N at pre-diagnosis times (negative clinical times)
  time_grid <- c(-500, -200, -100, 0)
  N <- compute_metastasis_count(model, time_grid, panel_width = 2)

  # N should be monotonically increasing before diagnosis
  expect_true(all(diff(N) > 0),
              label = "N should grow before diagnosis")
})

test_that("Non-resection models: N continues growing after diagnosis", {
  # Without resection, PT continues to produce metas
  # Theoretical: N(t) is monotonically increasing for all t
  # Use Model_Gompertz_dormancy with tau=0 for same dissemination as resection model
  model <- Model_Gompertz_dormancy(
    alpha = 0.003,
    mu = 1e-11,
    tau = 0,
    gamma = 0.67,
    K = 1e12,
    data = test_data_indiv_pt()
  )

  time_grid <- c(0, 500, 1000, 2000)
  N <- compute_metastasis_count(model, time_grid, panel_width = 2)

  # N should be monotonically increasing after diagnosis
  expect_true(all(diff(N) > 0),
              label = "N should continue growing without resection")
})

test_that("Model_Gompertz_partial_resection: N continues growing after resection", {
  # With partial resection, PT is reduced but continues to grow and produce metas
  # Theoretical: N(t) is monotonically increasing (reduced slope after resection)
  model <- test_model_partial_resection(remaining_fraction = 0.5)

  time_grid <- c(0, 500, 1000, 2000)
  N <- compute_metastasis_count(model, time_grid, panel_width = 2)

  # N should be monotonically increasing (reduced PT still produces metas)
  expect_true(all(diff(N) > 0),
              label = "N should continue growing with partial resection")
})

test_that("Model_Gompertz_resection vs non-resection: N diverges after diagnosis", {
  # After diagnosis, resection model N stays constant while non-resection grows
  # Use identical growth and dissemination functions for fair comparison

  # Create resection model
  model_resect <- test_model_resection()

  # Create non-resection model with SAME growth and dissemination functions
  # Use Model_Gompertz_dormancy with tau=0 (no dormancy delay)
  # This gives: PT=Gompertz(alpha,K), Diss=PowerLaw(mu,gamma) - same as resection
  model_no_resect <- Model_Gompertz_dormancy(
    alpha = 0.003,  # Same as test_model_resection
    mu = 1e-11,     # Same as test_model_resection
    tau = 0,        # No dormancy - immediate growth
    gamma = 0.67,   # Same as test_model_resection
    K = 1e12,       # Same as test_model_resection
    data = test_data_indiv_pt()
  )

  time_grid <- c(0, 1000)
  N_resect <- compute_metastasis_count(model_resect, time_grid, panel_width = 2)
  N_no_resect <- compute_metastasis_count(model_no_resect, time_grid, panel_width = 2)

  # At diagnosis (t=0), both should have the same N
  # (resection hasn't happened yet, same growth history)
  expect_equal(N_resect[1], N_no_resect[1], tolerance = 0.01,
               label = "N at diagnosis should be equal")

  # After diagnosis (t=1000):
  # - Resection model: N should plateau (PT removed)
  # - Non-resection model: N should continue growing
  growth_resect <- N_resect[2] - N_resect[1]
  growth_no_resect <- N_no_resect[2] - N_no_resect[1]

  # Resection growth should be near zero (plateau)
  # Note: Small non-zero value possible due to trapezoidal integration at boundary
  expect_lt(abs(growth_resect), 1e-4,
            label = "Resection model should plateau")

  # Non-resection should have positive growth
  expect_gt(growth_no_resect, 0,
            label = "Non-resection model should continue growing")

  # Non-resection growth should be much larger than resection growth
  expect_gt(growth_no_resect, growth_resect * 100,
            label = "Non-resection should grow much more than resection")
})

# --- Parameter Validation Tests ---

test_that("Model_Gompertz validates alpha parameter", {
  expect_error(
    Model_Gompertz(alpha = "invalid", mu = 5e-11, K = 1e12),
    class = "err_invalid_arg"
  )
})

test_that("Model_Gompertz validates mu parameter", {
  expect_error(
    Model_Gompertz(alpha = 0.003, mu = "invalid", K = 1e12),
    class = "err_invalid_arg"
  )
})

test_that("Model_Exponential validates parameters", {
  expect_error(
    Model_Exponential(V0 = "invalid", alpha = 0.01, mu = 1e-11),
    class = "err_invalid_arg"
  )
})
