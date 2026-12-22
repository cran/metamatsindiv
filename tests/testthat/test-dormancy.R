# Tests for the generic dormancy wrapper mechanism

test_that("with_dormancy creates a valid GrowthSubModel", {
  base <- Growth_Gompertz_alpha_K(c(1, 2))
  dormant <- with_dormancy(base, tau_idx = 3)

  expect_s3_class(dormant, "GrowthSubModel")
  expect_equal(dormant$parameters$number, 3)
  expect_equal(dormant$parameters$names, c("alpha", "K", "tau"))
})

test_that("dormancy shifts growth by tau", {
  base <- Growth_Gompertz_alpha_K(c(1, 2))
  dormant <- with_dormancy(base, tau_idx = 3)

  # Parameters: alpha = 0.01, K = 1e12, tau = 100 (dormancy days)
  param <- c(0.01, 1e12, 100)
  param_base <- c(0.01, 1e12)

  # Age x = 150, tau = 100 means effective age = 50
  # So growth at x=150 with dormancy should equal growth at x=50 without dormancy
  growth_dormant <- .call(dormant$growth_f, x = 150, param = param,
                           birth_time = 0, t_diag = 0)
  growth_base <- .call(base$growth_f, x = 50, param = param_base,
                        birth_time = 0, t_diag = 0)

  expect_equal(growth_dormant, growth_base)
})

test_that("time function adds tau to result", {
  base <- Growth_Gompertz_alpha_K(c(1, 2))
  dormant <- with_dormancy(base, tau_idx = 3)

  # Parameters: alpha = 0.01, K = 1e12, tau = 100
  param <- c(0.01, 1e12, 100)
  param_base <- c(0.01, 1e12)

  # Time to reach size x with dormancy should equal base time + tau
  target_size <- 1e6
  time_dormant <- .call(dormant$time_f, x = target_size, param = param,
                         birth_time = 0, t_diag = 0)
  time_base <- .call(base$time_f, x = target_size, param = param_base,
                      birth_time = 0, t_diag = 0)

  expect_equal(time_dormant, time_base + 100)
})

test_that("dormancy at early age returns initial size", {
  base <- Growth_Gompertz_alpha_K(c(1, 2))
  dormant <- with_dormancy(base, tau_idx = 3)

  # Parameters: alpha = 0.01, K = 1e12, tau = 100
  param <- c(0.01, 1e12, 100)

  # Age x = 50 < tau = 100, so effective age = -50
  # This should return the growth at negative age, which typically returns 1 (initial cell)
  growth_early <- .call(dormant$growth_f, x = 50, param = param,
                         birth_time = 0, t_diag = 0)

  # For Gompertz, growth at negative age returns 1 (initial condition)
  expect_equal(growth_early, 1)
})

test_that("dormant model can be converted to GrowthPT", {
  base <- Growth_Gompertz_alpha_K(c(1, 2))
  dormant <- with_dormancy(base, tau_idx = 3)
  pt <- as.GrowthPT(dormant)

  expect_s3_class(pt, "GrowthPT")
  expect_s3_class(pt, "GrowthSubModel")
  expect_equal(pt$parameters$number, 3)
})

test_that("dormant model can be converted to GrowthMeta", {
  base <- Growth_Gompertz_alpha_K(c(1, 2))
  dormant <- with_dormancy(base, tau_idx = 3)
  meta <- as.GrowthMeta(dormant)

  expect_s3_class(meta, "GrowthMeta")
  expect_s3_class(meta, "GrowthSubModel")
  expect_equal(meta$parameters$number, 3)
})

test_that("with_dormancy produces same results as hard-coded dormancy model", {
  # Create wrapped version
  base <- Growth_Gompertz_alpha_K(c(1, 2))
  wrapped <- with_dormancy(base, tau_idx = 3)

  # Create hard-coded version
  hardcoded <- Growth_Gompertz_dormancy_alpha_K_tau(c(1, 2, 3))

  # Parameters: alpha = 0.01, K = 1e12, tau = 50
  param <- c(0.01, 1e12, 50)

  # Test growth at various ages
  test_ages <- c(30, 70, 100, 200)
  for (age in test_ages) {
    growth_wrapped <- .call(wrapped$growth_f, x = age, param = param,
                             birth_time = 0, t_diag = 0)
    growth_hardcoded <- .call(hardcoded$growth_f, x = age, param = param,
                               birth_time = 0, t_diag = 0)
    expect_equal(growth_wrapped, growth_hardcoded, tolerance = 1e-10,
                 info = paste("age =", age))
  }

  # Test time function
  target_sizes <- c(1e3, 1e6, 1e9)
  for (size in target_sizes) {
    time_wrapped <- .call(wrapped$time_f, x = size, param = param,
                           birth_time = 0, t_diag = 0)
    time_hardcoded <- .call(hardcoded$time_f, x = size, param = param,
                             birth_time = 0, t_diag = 0)
    expect_equal(time_wrapped, time_hardcoded, tolerance = 1e-10,
                 info = paste("size =", size))
  }
})

test_that("wrappers can be composed: dormancy then resection", {
  base <- Growth_Gompertz_alpha_K(c(1, 2))
  dormant <- with_dormancy(base, tau_idx = 3)
  resected <- with_resection(dormant, t_resection_idx = 4)

  expect_s3_class(resected, "GrowthSubModel")
  expect_equal(resected$parameters$number, 4)
  expect_equal(resected$parameters$names, c("alpha", "K", "tau", "t_resection"))

  # Test the composed model
  # alpha = 0.01, K = 1e12, tau = 100, t_resection = 200
  param <- c(0.01, 1e12, 100, 200)
  base_param <- c(0.01, 1e12)

  # At age 150 (effective age 50 after dormancy), before resection (clinical_time < 200)
  # Expected: base Gompertz at effective age 50
  growth_composed <- .call(resected$growth_f, x = 150, param = param,
                            birth_time = 0, t_diag = 0)
  growth_expected <- .call(base$growth_f, x = 50, param = base_param,
                            birth_time = 0, t_diag = 0)
  expect_equal(growth_composed, growth_expected)

  # At age 350, after resection (clinical_time = 350 > 200)
  growth_after <- .call(resected$growth_f, x = 350, param = param,
                         birth_time = 0, t_diag = 0)
  expect_equal(growth_after, 0)
})

test_that("wrappers can be composed: resection then dormancy", {
  base <- Growth_Gompertz_alpha_K(c(1, 2))
  resected <- with_resection(base, t_resection_idx = 3)
  dormant <- with_dormancy(resected, tau_idx = 4)

  expect_s3_class(dormant, "GrowthSubModel")
  expect_equal(dormant$parameters$number, 4)
  expect_equal(dormant$parameters$names, c("alpha", "K", "t_resection", "tau"))

  # Verify it works (different behavior from dormancy-then-resection)
  # alpha = 0.01, K = 1e12, t_resection = 100, tau = 50
  param <- c(0.01, 1e12, 100, 50)
  base_param <- c(0.01, 1e12)

  # At age 150, effective age = 150 - 50 = 100, clinical_time = 100 (at resection)
  # Expected: base Gompertz at effective age 100 (at exactly t_resection, still alive)
  growth_composed <- .call(dormant$growth_f, x = 150, param = param,
                            birth_time = 0, t_diag = 0)
  growth_expected <- .call(base$growth_f, x = 100, param = base_param,
                            birth_time = 0, t_diag = 0)
  expect_equal(growth_composed, growth_expected)
})

test_that("with_dormancy preserves GrowthPT/GrowthMeta subclass on the wrapped submodel", {
  pt <- as.GrowthPT(Growth_Gompertz_alpha_K(c(1, 2)))
  dormant_pt <- with_dormancy(pt, tau_idx = 3)
  expect_s3_class(dormant_pt, "GrowthPT")
  expect_s3_class(dormant_pt, "GrowthSubModel")
  expect_equal(dormant_pt$pt_dim, pt$pt_dim)
  expect_equal(dormant_pt$pt_dimnames, pt$pt_dimnames)

  meta <- as.GrowthMeta(Growth_Gompertz_alpha_K(c(1, 2)), indep_growth = TRUE)
  dormant_meta <- with_dormancy(meta, tau_idx = 3)
  expect_s3_class(dormant_meta, "GrowthMeta")
  expect_s3_class(dormant_meta, "GrowthSubModel")
  expect_equal(dormant_meta$indep_growth, meta$indep_growth)
})

test_that("with_dormancy preserves model-specific subclasses (e.g. Gompertz_alpha_K)", {
  pt <- PTModel_Gompertz_alpha_K(idx = c(1, 2))
  dormant_pt <- with_dormancy(pt, tau_idx = 3)
  expect_s3_class(dormant_pt, "Gompertz_alpha_K")

  meta <- MetaModel_Gompertz_alpha_K(idx = c(1, 2))
  dormant_meta <- with_dormancy(meta, tau_idx = 3)
  expect_s3_class(dormant_meta, "Gompertz_alpha_K")
})

test_that("a ModelObject with dormant metastases can compute N(t) end-to-end", {
  # Drives a dormant model through the compiled backend: meta_growth must keep the GrowthMeta class and the wrapped growth function must be callable.
  model <- Model_Gompertz(alpha = 0.003, mu = 8e-12, K = 1e12,
                           data = test_data_indiv_pt()) %>%
    with_dormancy(target = "meta", tau_value = 100)

  expect_s3_class(model$meta_growth, "GrowthMeta")
  expect_true(supports_direct_integration(model))

  N <- compute_metastasis_count(model, 1000, panel_width = 10)
  expect_type(N, "double")
  expect_true(is.finite(N))
  expect_gte(N, 0)
})
