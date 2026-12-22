# Tests for the generic resection wrapper mechanism

test_that("with_resection creates a valid GrowthSubModel", {
  base <- Growth_Gompertz_alpha_K(c(1, 2))
  resected <- with_resection(base, t_resection_idx = 3)

  expect_s3_class(resected, "GrowthSubModel")
  expect_equal(resected$parameters$number, 3)
  expect_equal(resected$parameters$names, c("alpha", "K", "t_resection"))
})

test_that("with_resection works with partial resection", {
  base <- Growth_Gompertz_alpha_K(c(1, 2))
  resected <- with_resection(base, t_resection_idx = 3,
                              complete = FALSE, remaining_fraction_idx = 4)

  expect_s3_class(resected, "GrowthSubModel")
  expect_equal(resected$parameters$number, 4)
  expect_equal(resected$parameters$names, c("alpha", "K", "t_resection", "remaining_fraction"))
})

test_that("with_resection requires remaining_fraction_idx for partial resection", {
  base <- Growth_Gompertz_alpha_K(c(1, 2))
  expect_error(
    with_resection(base, t_resection_idx = 3, complete = FALSE),
    "remaining_fraction_idx is required"
  )
})

test_that("complete resection returns 0 after t_resection", {
  base <- Growth_Gompertz_alpha_K(c(1, 2))
  resected <- with_resection(base, t_resection_idx = 3)

  # Parameters: alpha = 0.01, K = 1e12, t_resection = 100 (clinical days)
  param <- c(0.01, 1e12, 100)

  # Before resection (t=50, birth_time=0, t_diag=0 -> clinical_time=50)
  growth_before <- .call(resected$growth_f, x = 50, param = param,
                          birth_time = 0, t_diag = 0)
  expect_gt(growth_before, 0)

  # After resection (t=150, clinical_time=150 > 100)
  growth_after <- .call(resected$growth_f, x = 150, param = param,
                         birth_time = 0, t_diag = 0)
  expect_equal(growth_after, 0)
})

test_that("time function bypasses cap when t_diag < 0", {
  base <- Growth_Gompertz_alpha_K(c(1, 2))
  resected <- with_resection(base, t_resection_idx = 3)

  # Parameters: alpha = 0.01, K = 1e12, t_resection = 100
  param <- c(0.01, 1e12, 100)

  # With t_diag = -1 (sentinel value), resection cap should be bypassed
  # Compare with base function
  time_resected <- .call(resected$time_f, x = 1e6, param = param,
                          birth_time = 0, t_diag = -1)
  time_base <- .call(base$time_f, x = 1e6, param = param[1:2],
                      birth_time = 0, t_diag = -1)

  expect_equal(time_resected, time_base)
})

test_that("resected model can be converted to GrowthPT", {
  base <- Growth_Gompertz_alpha_K(c(1, 2))
  resected <- with_resection(base, t_resection_idx = 3)
  pt <- as.GrowthPT(resected)

  expect_s3_class(pt, "GrowthPT")
  expect_s3_class(pt, "GrowthSubModel")
  expect_equal(pt$parameters$number, 3)
})

test_that("resected model can be converted to GrowthMeta", {
  base <- Growth_Gompertz_alpha_K(c(1, 2))
  resected <- with_resection(base, t_resection_idx = 3)
  meta <- as.GrowthMeta(resected)

  expect_s3_class(meta, "GrowthMeta")
  expect_s3_class(meta, "GrowthSubModel")
  expect_equal(meta$parameters$number, 3)
})

test_that("complete resection returns 0 after t_resection with different timing scenarios", {
  # Additional coverage for edge cases
  base <- Growth_Gompertz_alpha_K(c(1, 2))
  resected <- with_resection(base, t_resection_idx = 3)

  # Parameters: alpha = 0.01, K = 1e12, t_resection = 50 (clinical days)
  param <- c(0.01, 1e12, 50)

  # Test with non-zero birth_time
  # x = 100, birth_time = -50, t_diag = 0
  # clinical_time = birth_time + x - t_diag = -50 + 100 - 0 = 50 (exactly at resection)
  growth_at <- .call(resected$growth_f, x = 100, param = param,
                      birth_time = -50, t_diag = 0)
  expect_gt(growth_at, 0)  # At t_resection, still alive

  # x = 101, clinical_time = 51 > 50
  growth_after <- .call(resected$growth_f, x = 101, param = param,
                         birth_time = -50, t_diag = 0)
  expect_equal(growth_after, 0)

  # Test with non-zero t_diag
  # x = 50, birth_time = 0, t_diag = 10
  # clinical_time = 0 + 50 - 10 = 40 < 50
  growth_before <- .call(resected$growth_f, x = 50, param = param,
                          birth_time = 0, t_diag = 10)
  expect_gt(growth_before, 0)
})

test_that("with_resection preserves GrowthPT/GrowthMeta subclass on the wrapped submodel", {
  pt <- as.GrowthPT(Growth_Gompertz_alpha_K(c(1, 2)))
  resected_pt <- with_resection(pt, t_resection_idx = 3)
  expect_s3_class(resected_pt, "GrowthPT")
  expect_s3_class(resected_pt, "GrowthSubModel")
  expect_equal(resected_pt$pt_dim, pt$pt_dim)
  expect_equal(resected_pt$pt_dimnames, pt$pt_dimnames)

  meta <- as.GrowthMeta(Growth_Gompertz_alpha_K(c(1, 2)), indep_growth = TRUE)
  resected_meta <- with_resection(meta, t_resection_idx = 3)
  expect_s3_class(resected_meta, "GrowthMeta")
  expect_s3_class(resected_meta, "GrowthSubModel")
  expect_equal(resected_meta$indep_growth, meta$indep_growth)
})

test_that("with_resection preserves model-specific subclasses (e.g. Gompertz_alpha_K)", {
  pt <- PTModel_Gompertz_alpha_K(idx = c(1, 2))
  resected_pt <- with_resection(pt, t_resection_idx = 3)
  expect_s3_class(resected_pt, "Gompertz_alpha_K")

  meta <- MetaModel_Gompertz_alpha_K(idx = c(1, 2))
  resected_meta <- with_resection(meta, t_resection_idx = 3)
  expect_s3_class(resected_meta, "Gompertz_alpha_K")

  model <- Model_Gompertz(alpha = 0.003, mu = 8e-12, K = 1e12,
                           data = test_data_indiv_pt()) %>%
    with_resection(target = "pt", t_resection_value = 0)

  updated <- alpha_from_doubling_time(model, doubling_time = 100)
  expect_type(updated$parameters_value, "double")
  expect_true(is.finite(updated$parameters_value[1]))
})

test_that("a ModelObject with a resected PT can compute N(t) end-to-end", {
  # Drives a resected model through the compiled backend: pt_growth must keep the GrowthPT class (needed by supports_direct_integration()) and the wrapped growth function must be callable.
  model <- Model_Gompertz(alpha = 0.003, mu = 8e-12, K = 1e12,
                           data = test_data_indiv_pt()) %>%
    with_resection(target = "pt", t_resection_value = 0)

  expect_s3_class(model$pt_growth, "GrowthPT")
  expect_true(supports_direct_integration(model))

  N <- compute_metastasis_count(model, 1000, panel_width = 10)
  expect_type(N, "double")
  expect_true(is.finite(N))
  expect_gte(N, 0)
})
