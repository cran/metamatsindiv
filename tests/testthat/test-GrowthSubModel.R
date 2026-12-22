# Tests for GrowthSubModel class and growth model factories

# --- GrowthSubModel Constructor Tests ---

test_that("GrowthSubModel creates valid object with R functions", {
  params <- ParameterObject(
    names = c("V0", "alpha"),
    idx = c(1, 2),
    type = c(PARAM_TYPE_OWNED, PARAM_TYPE_OWNED),
    status = c(PARAM_STATUS_OPTIM, PARAM_STATUS_OPTIM)
  )

  growth_f <- ModelFunction(
    name = "Test growth",
    parameters_number = 2L,
    result_dim = 1L,
    extra_args = FALSE,
    f = FunctionImpl("growth_exponential", "metamatsindiv", "R")
  )

  time_f <- ModelFunction(
    name = "Test time",
    parameters_number = 2L,
    result_dim = 1L,
    extra_args = FALSE,
    f = FunctionImpl("time_exponential", "metamatsindiv", "R")
  )

  gsm <- GrowthSubModel(
    name = "Test Growth",
    parameters = params,
    growth_f = growth_f,
    time_f = time_f,
    ode = FALSE
  )

  expect_s3_class(gsm, "GrowthSubModel")
  expect_s3_class(gsm, "SubModel")
  expect_equal(gsm$name, "Test Growth")
  expect_false(gsm$ode)
})

test_that("GrowthSubModel rejects mismatched parameter count in growth_f", {
  params <- ParameterObject(
    names = c("V0", "alpha"),
    idx = c(1, 2),
    type = c(PARAM_TYPE_OWNED, PARAM_TYPE_OWNED),
    status = c(PARAM_STATUS_OPTIM, PARAM_STATUS_OPTIM)
  )

  growth_f <- ModelFunction(
    name = "Wrong params",
    parameters_number = 3L,  # mismatch: 3 vs 2
    result_dim = 1L,
    extra_args = FALSE,
    f = FunctionImpl("growth_exponential", "metamatsindiv", "R")
  )

  time_f <- ModelFunction(
    name = "Time",
    parameters_number = 2L,
    result_dim = 1L,
    extra_args = FALSE,
    f = FunctionImpl("time_exponential", "metamatsindiv", "R")
  )

  expect_error(
    GrowthSubModel(
      name = "Test",
      parameters = params,
      growth_f = growth_f,
      time_f = time_f
    ),
    class = "err_model_incompatible_param"
  )
})

test_that("GrowthSubModel rejects mismatched parameter count in time_f", {
  params <- ParameterObject(
    names = c("V0", "alpha"),
    idx = c(1, 2),
    type = c(PARAM_TYPE_OWNED, PARAM_TYPE_OWNED),
    status = c(PARAM_STATUS_OPTIM, PARAM_STATUS_OPTIM)
  )

  growth_f <- ModelFunction(
    name = "Growth",
    parameters_number = 2L,
    result_dim = 1L,
    extra_args = FALSE,
    f = FunctionImpl("growth_exponential", "metamatsindiv", "R")
  )

  time_f <- ModelFunction(
    name = "Wrong params",
    parameters_number = 3L,  # mismatch: 3 vs 2
    result_dim = 1L,
    extra_args = FALSE,
    f = FunctionImpl("time_exponential", "metamatsindiv", "R")
  )

  expect_error(
    GrowthSubModel(
      name = "Test",
      parameters = params,
      growth_f = growth_f,
      time_f = time_f
    ),
    class = "err_model_incompatible_param"
  )
})

test_that("GrowthSubModel rejects extra_args with non-ODE model", {
  params <- ParameterObject(
    names = c("V0", "alpha"),
    idx = c(1, 2),
    type = c(PARAM_TYPE_OWNED, PARAM_TYPE_OWNED),
    status = c(PARAM_STATUS_OPTIM, PARAM_STATUS_OPTIM)
  )

  growth_f <- ModelFunction(
    name = "Growth",
    parameters_number = 2L,
    result_dim = 1L,
    extra_args = TRUE,  # not allowed with ode = FALSE
    f = FunctionImpl("growth_exponential", "metamatsindiv", "R")
  )

  time_f <- ModelFunction(
    name = "Time",
    parameters_number = 2L,
    result_dim = 1L,
    extra_args = FALSE,
    f = FunctionImpl("time_exponential", "metamatsindiv", "R")
  )

  expect_error(
    GrowthSubModel(
      name = "Test",
      parameters = params,
      growth_f = growth_f,
      time_f = time_f,
      ode = FALSE
    ),
    class = "err_model_direct_extra_args"
  )
})

# --- Growth_Exponential Tests ---

test_that("Growth_Exponential creates valid GrowthSubModel", {
  growth <- Growth_Exponential(idx = c(1, 2))

  expect_s3_class(growth, "GrowthSubModel")
  expect_equal(growth$name, "Exponential growth")
  expect_equal(growth$parameters$names, c("V0", "alpha"))
})

test_that("Growth_Exponential requires 2-element idx", {
  expect_error(
    Growth_Exponential(idx = 1),
    class = "err_validation"
  )

  expect_error(
    Growth_Exponential(idx = c(1, 2, 3)),
    class = "err_validation"
  )
})

# --- Growth_Gompertz_alpha_K Tests ---

test_that("Growth_Gompertz_alpha_K creates valid GrowthSubModel", {
  growth <- Growth_Gompertz_alpha_K(idx = c(1, 2))

  expect_s3_class(growth, "GrowthSubModel")
  expect_equal(growth$name, "Gompertz growth (alpha, K)")
  expect_equal(growth$parameters$names, c("alpha", "K"))
})

test_that("Growth_Gompertz_alpha_K requires 2-element idx", {
  expect_error(
    Growth_Gompertz_alpha_K(idx = 1),
    class = "err_validation"
  )
})

# --- Growth_Gompertz_alpha_beta Tests ---

test_that("Growth_Gompertz_alpha_beta creates valid GrowthSubModel", {
  growth <- Growth_Gompertz_alpha_beta(idx = c(1, 2))

  expect_s3_class(growth, "GrowthSubModel")
  expect_equal(growth$name, "Gompertz growth (alpha, beta)")
  expect_equal(growth$parameters$names, c("alpha", "beta"))
})

# --- Growth_Gompertz_dormancy_alpha_K_tau Tests ---

test_that("Growth_Gompertz_dormancy creates valid GrowthSubModel", {
  growth <- Growth_Gompertz_dormancy_alpha_K_tau(idx = c(1, 2, 3))

  expect_s3_class(growth, "GrowthSubModel")
  expect_equal(growth$parameters$names, c("alpha", "K", "tau"))
})

test_that("Growth_Gompertz_dormancy requires 3-element idx", {
  expect_error(
    Growth_Gompertz_dormancy_alpha_K_tau(idx = c(1, 2)),
    class = "err_validation"
  )
})

# --- Growth_Logistic Tests ---

test_that("Growth_Logistic creates valid GrowthSubModel", {
  growth <- Growth_Logistic(idx = c(1, 2, 3))

  expect_s3_class(growth, "GrowthSubModel")
  expect_equal(growth$name, "Logistic growth")
  expect_equal(growth$parameters$names, c("V0", "r", "K"))
})

test_that("Growth_Logistic requires 3-element idx", {
  expect_error(
    Growth_Logistic(idx = c(1, 2)),
    class = "err_validation"
  )
})

# --- PTModel_* Tests ---

test_that("PTModel_Exponential creates GrowthPT", {
  pt <- PTModel_Exponential(idx = c(1, 2))

  expect_s3_class(pt, "GrowthPT")
  expect_s3_class(pt, "GrowthSubModel")
})

test_that("PTModel_Gompertz_alpha_K creates GrowthPT", {
  pt <- PTModel_Gompertz_alpha_K(idx = c(1, 2))

  expect_s3_class(pt, "GrowthPT")
  expect_equal(pt$parameters$names, c("alpha", "K"))
})

test_that("PTModel_Gompertz_alpha_beta creates GrowthPT", {
  pt <- PTModel_Gompertz_alpha_beta(idx = c(1, 2))

  expect_s3_class(pt, "GrowthPT")
  expect_equal(pt$parameters$names, c("alpha", "beta"))
})

test_that("PTModel_Gompertz_dormancy creates GrowthPT", {
  pt <- PTModel_Gompertz_dormancy_alpha_K_tau(idx = c(1, 2, 3))

  expect_s3_class(pt, "GrowthPT")
  expect_equal(pt$parameters$names, c("alpha", "K", "tau"))
})

test_that("PTModel_Logistic creates GrowthPT", {
  pt <- PTModel_Logistic(idx = c(1, 2, 3))

  expect_s3_class(pt, "GrowthPT")
  expect_equal(pt$parameters$names, c("V0", "r", "K"))
})

# --- MetaModel_* Tests ---

test_that("MetaModel_Exponential creates GrowthMeta", {
  meta <- MetaModel_Exponential(idx = c(1, 2))

  expect_s3_class(meta, "GrowthMeta")
  expect_s3_class(meta, "GrowthSubModel")
})

test_that("MetaModel_Gompertz_alpha_K creates GrowthMeta", {
  meta <- MetaModel_Gompertz_alpha_K(idx = c(1, 2))

  expect_s3_class(meta, "GrowthMeta")
  expect_equal(meta$parameters$names, c("alpha", "K"))
})

test_that("MetaModel_Gompertz_alpha_beta creates GrowthMeta", {
  meta <- MetaModel_Gompertz_alpha_beta(idx = c(1, 2))

  expect_s3_class(meta, "GrowthMeta")
})

test_that("MetaModel_Gompertz_dormancy creates GrowthMeta", {
  meta <- MetaModel_Gompertz_dormancy_alpha_K_tau(idx = c(1, 2, 3))

  expect_s3_class(meta, "GrowthMeta")
})

test_that("MetaModel_Logistic creates GrowthMeta", {
  meta <- MetaModel_Logistic(idx = c(1, 2, 3))

  expect_s3_class(meta, "GrowthMeta")
})

# --- as.GrowthPT / as.GrowthMeta Tests ---

test_that("as.GrowthPT converts GrowthSubModel to GrowthPT", {
  growth <- Growth_Exponential(idx = c(1, 2))
  pt <- as.GrowthPT(growth, pt_dim = 1, pt_dimnames = "Vp")

  expect_s3_class(pt, "GrowthPT")
  expect_equal(pt$pt_dim, 1)
  expect_equal(pt$pt_dimnames, "Vp")
})

test_that("as.GrowthMeta converts GrowthSubModel to GrowthMeta", {
  growth <- Growth_Exponential(idx = c(1, 2))
  meta <- as.GrowthMeta(growth, indep_growth = TRUE)

  expect_s3_class(meta, "GrowthMeta")
  expect_true(meta$indep_growth)
})

# --- growth() generic Tests ---

test_that("growth computes correct exponential values", {
  growth_model <- Growth_Exponential(idx = c(1, 2))
  params <- c(1, 0.01)  # V0 = 1, alpha = 0.01

  result <- growth(growth_model, x = 100, birth_time = 0, t_diag = -1, param = params)

  expected <- 1 * exp(0.01 * 100)
  expect_equal(result, expected)
})

test_that("growth handles vector inputs", {
  growth_model <- Growth_Exponential(idx = c(1, 2))
  params <- c(1, 0.01)

  result <- growth(growth_model, x = c(0, 50, 100), birth_time = 0, t_diag = -1, param = params)

  expect_length(result, 3)
  expect_equal(result[1], 1)  # V0 at t=0
})

# --- time_to_growth() generic Tests ---

test_that("time_to_growth computes correct exponential values", {
  growth_model <- Growth_Exponential(idx = c(1, 2))
  params <- c(1, 0.01)  # V0 = 1, alpha = 0.01

  result <- time_to_growth(growth_model, x = exp(1), birth_time = 0, t_diag = -1, param = params)

  expected <- log(exp(1) / 1) / 0.01
  expect_equal(result, expected)
})

test_that("time_to_growth handles vector inputs", {
  growth_model <- Growth_Exponential(idx = c(1, 2))
  params <- c(1, 0.01)

  result <- time_to_growth(growth_model, x = c(1, 10, 100), birth_time = 0, t_diag = -1, param = params)

  expect_length(result, 3)
  expect_equal(result[1], 0)  # time to reach V0 is 0
})

# --- Inverse Property Tests ---

test_that("time_to_growth is inverse of growth for exponential", {
  growth_model <- Growth_Exponential(idx = c(1, 2))
  params <- c(1, 0.01)

  t_original <- 100
  size <- growth(growth_model, x = t_original, birth_time = 0, t_diag = -1, param = params)
  t_recovered <- time_to_growth(growth_model, x = size, birth_time = 0, t_diag = -1, param = params)

  expect_equal(t_recovered, t_original, tolerance = 1e-10)
})

test_that("time_to_growth is inverse of growth for Gompertz alpha-K", {
  growth_model <- Growth_Gompertz_alpha_K(idx = c(1, 2))
  params <- c(0.003, 1e12)  # alpha, K

  t_original <- 1000
  size <- growth(growth_model, x = t_original, birth_time = 0, t_diag = -1, param = params)
  t_recovered <- time_to_growth(growth_model, x = size, birth_time = 0, t_diag = -1, param = params)

  expect_equal(t_recovered, t_original, tolerance = 1e-6)
})

test_that("time_to_growth is inverse of growth for logistic", {
  growth_model <- Growth_Logistic(idx = c(1, 2, 3))
  params <- c(1, 0.01, 1e10)  # V0, r, K

  t_original <- 500
  size <- growth(growth_model, x = t_original, birth_time = 0, t_diag = -1, param = params)
  t_recovered <- time_to_growth(growth_model, x = size, birth_time = 0, t_diag = -1, param = params)

  expect_equal(t_recovered, t_original, tolerance = 1e-6)
})

# --- print/toString Tests ---

test_that("toString produces readable output", {
  growth <- Growth_Exponential(idx = c(1, 2))

  result <- toString(growth)
  expect_type(result, "character")
  expect_match(result, "GrowthSubModel")
  expect_match(result, "2 parameters")
})

test_that("print returns object invisibly", {
  growth <- Growth_Exponential(idx = c(1, 2))

  expect_output(result <- print(growth))
  expect_identical(result, growth)
})

test_that("print shows growth function name", {
  growth <- Growth_Gompertz_alpha_K(idx = c(1, 2))

  output <- capture.output(print(growth))
  expect_true(any(grepl("Gompertz", output)))
})
