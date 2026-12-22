# Tests for growth R functions

# --- Exponential Growth Tests ---
# Note: growth_exponential takes (x, params, PT, meta) where params = c(V0, alpha)

test_that("growth_exponential computes correct values", {
  params <- c(1, 0.01)  # V0=1, alpha=0.01

  # At t=0, size should be V0
  expect_equal(growth_exponential(0, params, NA, NA), 1)

  # At t=100, size should be V0 * exp(alpha * 100)
  expected <- 1 * exp(0.01 * 100)
  expect_equal(growth_exponential(100, params, NA, NA), expected)
})

test_that("time_exponential is inverse of growth_exponential", {
  params <- c(1, 0.01)  # V0=1, alpha=0.01

  t_original <- 100
  size <- growth_exponential(t_original, params, NA, NA)
  t_recovered <- time_exponential(size, params, NA, NA)

  expect_equal(t_recovered, t_original, tolerance = 1e-10)
})

test_that("time_exponential computes correct values", {
  params <- c(1, 0.01)  # V0=1, alpha=0.01

  # Time to reach V0 should be 0
  expect_equal(time_exponential(1, params, NA, NA), 0)

  # Time to reach exp(1) with alpha=1 and V0=1
  params2 <- c(1, 1)  # V0=1, alpha=1
  expect_equal(time_exponential(exp(1), params2, NA, NA), 1)
})

# --- Gompertz Alpha-K Tests ---
# Note: gompertz_alpha_K takes (x, alpha, K) - individual parameters, not a vector

test_that("gompertz_alpha_K approaches carrying capacity", {
  alpha <- 0.01
  K <- 1e12

  # At very large t, size approaches K
  large_t <- 5000
  size_large <- gompertz_alpha_K(large_t, alpha, K)

  # Size should be approaching K but still less
  expect_lt(size_large, K)
  expect_gt(size_large, K * 0.001)  # Should be significant fraction of K
})

test_that("time_gompertz_alpha_K is inverse of gompertz_alpha_K", {
  alpha <- 0.003
  K <- 1e12

  t_original <- 1000
  size <- gompertz_alpha_K(t_original, alpha, K)
  t_recovered <- time_gompertz_alpha_K(size, alpha, K)

  expect_equal(t_recovered, t_original, tolerance = 1e-6)
})

# --- Gompertz Alpha-Beta Tests ---
# Note: gompertz_alpha_beta takes (x, alpha, beta) - individual parameters

test_that("time_gompertz_alpha_beta is inverse of gompertz_alpha_beta", {
  alpha <- 0.01
  beta <- 0.001

  t_original <- 500
  size <- gompertz_alpha_beta(t_original, alpha, beta)
  t_recovered <- time_gompertz_alpha_beta(size, alpha, beta)

  expect_equal(t_recovered, t_original, tolerance = 1e-6)
})

# --- Logistic Growth Tests ---
# Note: growth_logistic takes (x, params, PT, meta) where params = c(V0, r, K)

test_that("growth_logistic computes correct values", {
  params <- c(1, 0.01, 1e12)  # V0=1, r=0.01, K=1e12

  # At t=0, size should be V0
  expect_equal(growth_logistic(0, params, NA, NA), 1)

  # Size should be bounded by K (allowing equality at limit)
  large_t <- 10000
  size <- growth_logistic(large_t, params, NA, NA)
  expect_lte(size, params[3])  # should be at most K
})

test_that("time_logistic is inverse of growth_logistic", {
  params <- c(1, 0.01, 1e10)  # V0=1, r=0.01, K=1e10

  t_original <- 500
  size <- growth_logistic(t_original, params, NA, NA)
  t_recovered <- time_logistic(size, params, NA, NA)

  expect_equal(t_recovered, t_original, tolerance = 1e-6)
})

# --- Monotonicity Tests ---

test_that("growth functions are monotonically increasing", {
  times <- seq(0, 1000, by = 100)

  # Exponential
  params_exp <- c(1, 0.01)  # V0=1, alpha=0.01
  sizes_exp <- growth_exponential(times, params_exp, NA, NA)
  expect_true(all(diff(sizes_exp) > 0))

  # Gompertz alpha-K
  alpha <- 0.01
  K <- 1e12
  sizes_gom <- sapply(times, function(t) gompertz_alpha_K(t, alpha, K))
  expect_true(all(diff(sizes_gom) > 0))

  # Logistic
  params_log <- c(1, 0.01, 1e12)  # V0=1, r=0.01, K=1e12
  sizes_log <- growth_logistic(times, params_log, NA, NA)
  expect_true(all(diff(sizes_log) > 0))
})

# --- Edge Cases ---

test_that("growth functions handle zero time", {
  expect_equal(growth_exponential(0, c(1, 0.01), NA, NA), 1)
  expect_equal(gompertz_alpha_K(0, 0.01, 1e12), 1)
  expect_equal(gompertz_alpha_beta(0, 0.01, 0.001), 1)
  expect_equal(growth_logistic(0, c(1, 0.01, 1e12), NA, NA), 1)
})

test_that("time functions return zero for initial size", {
  expect_equal(time_exponential(1, c(1, 0.01), NA, NA), 0)
  expect_equal(time_gompertz_alpha_K(1, 0.01, 1e12), 0)
  expect_equal(time_gompertz_alpha_beta(1, 0.01, 0.001), 0)
  expect_equal(time_logistic(1, c(1, 0.01, 1e12), NA, NA), 0)
})
