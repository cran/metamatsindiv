# Tests for DissFunction class and dissemination model factories

# --- DissFunction Constructor Tests ---

test_that("DissFunction creates valid object", {
  params <- ParameterObject(
    names = "mu",
    idx = 1,
    type = PARAM_TYPE_OWNED,
    status = PARAM_STATUS_OPTIM_LOG
  )

  f <- ModelFunction(
    name = "Test diss",
    parameters_number = 1L,
    result_dim = 1L,
    extra_args = FALSE,
    f = FunctionImpl("diss_constant", "metamatsindiv", "R")
  )

  df <- DissFunction(name = "Test Diss", parameters = params, f = f)

  expect_s3_class(df, "DissFunction")
  expect_s3_class(df, "SubModel")
  expect_equal(df$name, "Test Diss")
})

test_that("DissFunction rejects mismatched parameter count", {
  params <- ParameterObject(
    names = c("mu", "gamma"),
    idx = c(1, 2),
    type = c(PARAM_TYPE_OWNED, PARAM_TYPE_OWNED),
    status = c(PARAM_STATUS_OPTIM_LOG, PARAM_STATUS_OPTIM)
  )

  f <- ModelFunction(
    name = "Wrong params",
    parameters_number = 1L,  # mismatch: 1 vs 2
    result_dim = 1L,
    extra_args = FALSE,
    f = FunctionImpl("diss_constant", "metamatsindiv", "R")
  )

  expect_error(
    DissFunction(name = "Test", parameters = params, f = f),
    class = "err_model_incompatible_param"
  )
})

# --- DissModel_Constant Tests ---

test_that("DissModel_Constant creates valid DissFunction", {
  diss <- DissModel_Constant(idx = 1)

  expect_s3_class(diss, "DissFunction")
  expect_equal(diss$name, "Constant dissemination")
  expect_equal(diss$parameters$names, "d")
  expect_equal(diss$parameters$status, c(d = PARAM_STATUS_OPTIM_LOG))
})

test_that("DissModel_Constant requires single idx", {
  expect_error(
    DissModel_Constant(idx = c(1, 2)),
    class = "err_validation"
  )
})

# --- DissModel_Simple Tests ---

test_that("DissModel_Simple creates valid DissFunction", {
  diss <- DissModel_Simple(idx = 1)

  expect_s3_class(diss, "DissFunction")
  expect_equal(diss$name, "Proportional dissemination")
  expect_equal(diss$parameters$names, "mu")
  expect_equal(diss$parameters$status, c(mu = PARAM_STATUS_OPTIM_LOG))
})

test_that("DissModel_Simple requires single idx", {
  expect_error(
    DissModel_Simple(idx = c(1, 2)),
    class = "err_validation"
  )
})

# --- DissModel_Gamma Tests ---

test_that("DissModel_Gamma creates valid DissFunction", {
  diss <- DissModel_Gamma(idx = c(1, 2))

  expect_s3_class(diss, "DissFunction")
  expect_equal(diss$name, "Power-law dissemination (V^gamma)")
  expect_equal(diss$parameters$names, c("mu", "gamma"))
})

test_that("DissModel_Gamma has correct status for each parameter", {
  diss <- DissModel_Gamma(idx = c(1, 2))

  # mu is log-scale optimized, gamma is linear-scale
  expect_equal(diss$parameters$status["mu"], c(mu = PARAM_STATUS_OPTIM_LOG))
  expect_equal(diss$parameters$status["gamma"], c(gamma = PARAM_STATUS_OPTIM))
})

test_that("DissModel_Gamma requires 2-element idx", {
  expect_error(
    DissModel_Gamma(idx = 1),
    class = "err_validation"
  )

  expect_error(
    DissModel_Gamma(idx = c(1, 2, 3)),
    class = "err_validation"
  )
})

# --- diss_constant() Function Tests ---

test_that("diss_constant returns constant value regardless of tumor size", {
  param <- c(0.001)

  result1 <- diss_constant(x = 1e6, param = param)
  result2 <- diss_constant(x = 1e9, param = param)
  result3 <- diss_constant(x = 1, param = param)

  expect_equal(result1, 0.001)
  expect_equal(result2, 0.001)
  expect_equal(result3, 0.001)
})

test_that("diss_constant handles vector inputs", {
  param <- c(0.001)
  sizes <- c(100, 1000, 10000)

  result <- diss_constant(x = sizes, param = param)

  expect_length(result, 3)
  expect_true(all(result == 0.001))
})

# --- Parameter Index Tests ---

test_that("DissModel_Constant uses specified index", {
  diss <- DissModel_Constant(idx = 5)

  expect_equal(diss$parameters$idx, c(d = 5))
})

test_that("DissModel_Simple uses specified index", {
  diss <- DissModel_Simple(idx = 3)

  expect_equal(diss$parameters$idx, c(mu = 3))
})

test_that("DissModel_Gamma uses specified indices", {
  diss <- DissModel_Gamma(idx = c(4, 5))

  expect_equal(diss$parameters$idx, c(mu = 4, gamma = 5))
})

# --- get_idx_optim_log Tests ---

test_that("get_idx_optim_log returns log-scale optimized indices", {
  diss <- DissModel_Gamma(idx = c(4, 5))

  result <- get_idx_optim_log(diss)
  # Only mu is OPTIM_LOG, gamma is OPTIM
  expect_equal(result, c(mu = 4))
})

# --- print/toString Tests ---

test_that("toString produces readable output for DissFunction", {
  diss <- DissModel_Gamma(idx = c(1, 2))

  result <- toString(diss)
  expect_type(result, "character")
  expect_match(result, "DissFunction")
  expect_match(result, "2 parameters")
})

test_that("print returns object invisibly", {
  diss <- DissModel_Simple(idx = 1)

  expect_output(result <- print(diss))
  expect_identical(result, diss)
})

test_that("print shows dissemination function name", {
  diss <- DissModel_Gamma(idx = c(1, 2))

  output <- capture.output(print(diss))
  expect_true(any(grepl("dissemination", output, ignore.case = TRUE)))
})
