# Tests for ModelObject class (constructor and core functionality)

# --- Constructor Tests ---

test_that("ModelObject creates valid object with all components", {
  model <- test_model_simple(with_data = TRUE)

  expect_s3_class(model, "ModelObject")
  expect_s3_class(model$pt_growth, "GrowthPT")
  expect_s3_class(model$meta_growth, "GrowthMeta")
  expect_s3_class(model$dissemination, "DissFunction")
  expect_s3_class(model$data, "DataIndiv")
})

test_that("ModelObject creates valid object without data", {
  model <- test_model_simple(with_data = FALSE)

  expect_s3_class(model, "ModelObject")
  expect_s3_class(model$data, "DataIndiv")
  expect_equal(nrow(model$data$tumor_data), 0)
})

# --- Parameter Index Validation Tests ---

test_that("ModelObject rejects PT param index > param vector length", {
  pt <- PTModel_Gompertz_alpha_K(idx = c(10, 11))  # indices too high
  meta <- MetaModel_Gompertz_alpha_K(idx = c(1, 2))
  diss <- DissModel_Simple(idx = 3)

  # Make meta share alpha with pt
  meta$parameters$type["alpha"] <- PARAM_TYPE_SHARED
  meta$parameters$status["alpha"] <- NA

  expect_error(
    ModelObject(
      name = "Test",
      pt_growth = pt,
      meta_growth = meta,
      dissemination = diss,
      initial_param = c(0.003, 1e12, 1e-11)  # only 3 params, but PT needs idx 10,11
    ),
    class = "err_model_param_index"
  )
})

test_that("ModelObject rejects meta param index > param vector length", {
  pt <- PTModel_Gompertz_alpha_K(idx = c(1, 2))
  meta <- MetaModel_Gompertz_alpha_K(idx = c(10, 11))  # indices too high
  diss <- DissModel_Simple(idx = 3)

  expect_error(
    ModelObject(
      name = "Test",
      pt_growth = pt,
      meta_growth = meta,
      dissemination = diss,
      initial_param = c(0.003, 1e12, 1e-11)
    ),
    class = "err_model_param_index"
  )
})

test_that("ModelObject rejects diss param index > param vector length", {
  pt <- PTModel_Gompertz_alpha_K(idx = c(1, 2))
  meta <- MetaModel_Gompertz_alpha_K(idx = c(1, 2))
  meta$parameters$type <- c(alpha = PARAM_TYPE_SHARED, K = PARAM_TYPE_SHARED)
  meta$parameters$status <- c(alpha = NA, K = NA)
  diss <- DissModel_Simple(idx = 10)  # index too high

  expect_error(
    ModelObject(
      name = "Test",
      pt_growth = pt,
      meta_growth = meta,
      dissemination = diss,
      initial_param = c(0.003, 1e12, 1e-11)
    ),
    class = "err_model_param_index"
  )
})

# --- Parameter Sharing Tests ---

test_that("ModelObject with exponential model has correct param structure", {
  model <- test_model_exponential(with_data = FALSE)

  expect_s3_class(model, "ModelObject")
  expect_equal(model$pt_growth$parameters$names, c("V0", "alpha"))
})

# --- growth() on ModelObject Tests ---

test_that("growth computes PT growth correctly", {
  model <- test_model_simple()

  # At t=0, growth should be initial size (1 cell for Gompertz)
  size_at_0 <- growth(model, x = 0, birth_time = 0, t_diag = -1, type = "PT")
  expect_equal(size_at_0, 1)

  # At t>0, growth should increase
  size_at_1000 <- growth(model, x = 1000, birth_time = 0, t_diag = -1, type = "PT")
  expect_gt(size_at_1000, 1)
})

test_that("growth computes meta growth correctly", {
  model <- test_model_simple()

  size_at_0 <- growth(model, x = 0, birth_time = 0, t_diag = -1, type = "meta")
  expect_equal(size_at_0, 1)

  size_at_1000 <- growth(model, x = 1000, birth_time = 0, t_diag = -1, type = "meta")
  expect_gt(size_at_1000, 1)
})

test_that("growth handles vector time inputs", {
  model <- test_model_simple()

  sizes <- growth(model, x = c(0, 500, 1000), birth_time = 0, t_diag = -1, type = "PT")

  expect_length(sizes, 3)
  expect_equal(sizes[1], 1)
  expect_lt(sizes[1], sizes[2])
  expect_lt(sizes[2], sizes[3])
})

test_that("growth rejects invalid type", {
  model <- test_model_simple()

  expect_error(
    growth(model, x = 100, birth_time = 0, t_diag = -1, type = "invalid"),
    class = "err_validation"
  )
})

# --- time_to_growth() on ModelObject Tests ---

test_that("time_to_growth computes correct inverse for PT", {
  model <- test_model_simple()

  # Time to reach initial size (1 cell) should be 0
  time_to_1 <- time_to_growth(model, x = 1, birth_time = 0, t_diag = -1, type = "PT")
  expect_equal(time_to_1, 0)
})

test_that("time_to_growth computes correct inverse for meta", {
  model <- test_model_simple()

  time_to_1 <- time_to_growth(model, x = 1, birth_time = 0, t_diag = -1, type = "meta")
  expect_equal(time_to_1, 0)
})

test_that("time_to_growth is inverse of growth", {
  model <- test_model_simple()

  t_original <- 1000
  size <- growth(model, x = t_original, birth_time = 0, t_diag = -1, type = "PT")
  t_recovered <- time_to_growth(model, x = size, birth_time = 0, t_diag = -1, type = "PT")

  expect_equal(t_recovered, t_original, tolerance = 1e-6)
})

# --- check_parameters_inbounds Tests ---

test_that("check_parameters_inbounds passes for valid model", {
  model <- test_model_simple()

  expect_silent(check_parameters_inbounds(model))
})

# --- meta_birth_times Tests ---

test_that("meta_birth_times returns increasing times", {
  model <- test_model_simple()

  birth_times <- meta_birth_times(model, t_max = 5000, panel_width = 10)

  if (length(birth_times) > 1) {
    # Birth times should be non-decreasing
    expect_true(all(diff(birth_times) >= 0))
  }
})

# --- meta_distrib Tests ---

test_that("meta_distrib returns numeric vector of sizes", {
  model <- test_model_simple()

  sizes <- meta_distrib(model, t = 365, panel_width = 10)

  expect_type(sizes, "double")
  # All sizes should be positive (tumors)
  if (length(sizes) > 0) {
    expect_true(all(sizes > 0))
  }
})

test_that("meta_distrib sizes increase with observation time", {
  model <- test_model_simple()

  sizes_1y <- meta_distrib(model, t = 365, panel_width = 10)
  sizes_2y <- meta_distrib(model, t = 730, panel_width = 10)

  # At later time, should have more and/or larger metastases
  if (length(sizes_1y) > 0 && length(sizes_2y) > 0) {
    expect_gte(sum(sizes_2y), sum(sizes_1y))
  }
})

# --- Parameter Name Sanitization Tests ---

test_that("ModelObject sanitizes duplicate parameter names", {
  # When PT and meta have same param names but different indices,
  # names should be disambiguated with .pt/.meta suffixes
  pt <- PTModel_Gompertz_alpha_K(idx = c(1, 2))
  meta <- MetaModel_Gompertz_alpha_K(idx = c(3, 4))  # different indices = different params
  diss <- DissModel_Simple(idx = 5)

  model <- suppressWarnings(ModelObject(
    name = "Test",
    pt_growth = pt,
    meta_growth = meta,
    dissemination = diss,
    initial_param = c(0.003, 1e12, 0.002, 1e11, 1e-11)
  ))
  
  # PT params should get .pt suffix
  expect_true("alpha.pt" %in% model$pt_growth$parameters$names)
  expect_true("K.pt" %in% model$pt_growth$parameters$names)

  # Meta params should get .meta suffix
  expect_true("alpha.meta" %in% model$meta_growth$parameters$names)
  expect_true("K.meta" %in% model$meta_growth$parameters$names)
})
