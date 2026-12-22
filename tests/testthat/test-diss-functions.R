# Tests for dissemination R and C++ functions

# --- R Function: diss_constant Tests ---

test_that("diss_constant uses first parameter value", {
  # Even if extra values in param, should use first
  param <- c(0.001, 0.5)

  result <- diss_constant(1e6, param, NULL, NULL)

  expect_equal(result, 0.001)
})

# --- dissrate() Tests ---

test_that("dissrate is mu times the number of cells of a 10 mm tumor to the power gamma", {
  n10 <- pi / 6 * 10^3 * 1e6  # cells in a 10 mm sphere (1e6 cells/mm3)

  expect_equal(dissrate(mu = 1e-8, gamma = 1), 1e-8 * n10)
  expect_equal(dissrate(mu = 1e-6, gamma = 2 / 3), 1e-6 * n10^(2 / 3))
  expect_equal(dissrate(mu = 0.5, gamma = 0), 0.5)
  expect_equal(dissrate(mu = c(1e-8, 2e-8), gamma = 1), c(1, 2) * 1e-8 * n10)
})
