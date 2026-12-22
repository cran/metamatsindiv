# Tests for SubModel class

# --- Constructor Tests ---

test_that("SubModel creates valid object", {
  params <- ParameterObject(
    names = "rate",
    idx = 1,
    type = PARAM_TYPE_OWNED,
    status = PARAM_STATUS_OPTIM
  )
  sm <- SubModel(name = "Test model", parameters = params)

  expect_s3_class(sm, "SubModel")
  expect_equal(sm$name, "Test model")
  expect_s3_class(sm$parameters, "ParameterObject")
})

test_that("SubModel requires character name", {
  params <- ParameterObject(
    names = "rate",
    idx = 1,
    type = PARAM_TYPE_OWNED,
    status = PARAM_STATUS_OPTIM
  )

  expect_error(
    SubModel(name = 123, parameters = params),
    class = "err_invalid_arg"
  )
})

test_that("SubModel requires ParameterObject", {
  expect_error(
    SubModel(name = "Test", parameters = list()),
    class = "err_invalid_arg"
  )
})

# --- get_parameters() Tests ---

test_that("get_parameters returns ParameterObject", {
  params <- ParameterObject(
    names = c("a", "b"),
    idx = c(1, 2),
    type = c(PARAM_TYPE_OWNED, PARAM_TYPE_OWNED),
    status = c(PARAM_STATUS_OPTIM, PARAM_STATUS_FIXED)
  )
  sm <- SubModel(name = "Test", parameters = params)

  result <- get_parameters(sm)
  expect_s3_class(result, "ParameterObject")
  expect_equal(result$names, c("a", "b"))
})

# --- set_param_idx() Tests ---

test_that("set_param_idx updates parameter indices", {
  params <- ParameterObject(
    names = c("a", "b"),
    idx = c(1, 2),
    type = c(PARAM_TYPE_OWNED, PARAM_TYPE_OWNED),
    status = c(PARAM_STATUS_OPTIM, PARAM_STATUS_FIXED)
  )
  sm <- SubModel(name = "Test", parameters = params)

  sm <- set_param_idx(sm, c(3, 4))

  expect_equal(sm$parameters$idx, c(3, 4))
})

test_that("set_param_idx validates index", {
  params <- ParameterObject(
    names = "a",
    idx = 1,
    type = PARAM_TYPE_OWNED,
    status = PARAM_STATUS_OPTIM
  )
  sm <- SubModel(name = "Test", parameters = params)

  expect_error(
    set_param_idx(sm, -1),
    class = "err_validation"
  )
})

# --- get_idx_optim() Tests ---

test_that("get_idx_optim delegates to ParameterObject", {
  params <- ParameterObject(
    names = c("a", "b", "c"),
    idx = c(1, 2, 3),
    type = rep(PARAM_TYPE_OWNED, 3),
    status = c(PARAM_STATUS_OPTIM, PARAM_STATUS_FIXED, PARAM_STATUS_OPTIM_LOG)
  )
  sm <- SubModel(name = "Test", parameters = params)

  result <- get_idx_optim(sm)
  expect_equal(result, c(a = 1, c = 3))
})

# --- get_idx_optim_log() Tests ---

test_that("get_idx_optim_log delegates to ParameterObject", {
  params <- ParameterObject(
    names = c("a", "b", "c"),
    idx = c(1, 2, 3),
    type = rep(PARAM_TYPE_OWNED, 3),
    status = c(PARAM_STATUS_OPTIM, PARAM_STATUS_FIXED, PARAM_STATUS_OPTIM_LOG)
  )
  sm <- SubModel(name = "Test", parameters = params)

  result <- get_idx_optim_log(sm)
  expect_equal(result, c(c = 3))
})

# --- set_param_optim() Tests ---

test_that("set_param_optim updates parameter status", {
  params <- ParameterObject(
    names = c("a", "b"),
    idx = c(1, 2),
    type = c(PARAM_TYPE_OWNED, PARAM_TYPE_OWNED),
    status = c(PARAM_STATUS_OPTIM, PARAM_STATUS_FIXED)
  )
  sm <- SubModel(name = "Test", parameters = params)

  sm <- set_param_optim(sm, a = "fixed", b = "optim")

  expect_equal(sm$parameters$status["a"], c(a = PARAM_STATUS_FIXED))
  expect_equal(sm$parameters$status["b"], c(b = PARAM_STATUS_OPTIM))
})

# --- set_param_bounds() Tests ---

test_that("set_param_bounds updates bounds", {
  params <- ParameterObject(
    names = "a",
    idx = 1,
    type = PARAM_TYPE_OWNED,
    status = PARAM_STATUS_OPTIM
  )
  sm <- SubModel(name = "Test", parameters = params)

  sm <- set_param_bounds(sm, a = c(0, 10))

  expect_equal(sm$parameters$bounds$lower["a"], c(a = 0))
  expect_equal(sm$parameters$bounds$upper["a"], c(a = 10))
})

# --- get_param_bounds() Tests ---

test_that("get_param_bounds returns correct bounds", {
  params <- ParameterObject(
    names = "a",
    idx = 1,
    type = PARAM_TYPE_OWNED,
    status = PARAM_STATUS_OPTIM,
    bounds = list(a = c(0, 10))
  )
  sm <- SubModel(name = "Test", parameters = params)

  bounds <- get_param_bounds(sm)
  expect_equal(bounds$lower, c(a = 0))
  expect_equal(bounds$upper, c(a = 10))
})

# --- check_parameters_inbounds() Tests ---

test_that("check_parameters_inbounds passes for valid values", {
  params <- ParameterObject(
    names = "a",
    idx = 1,
    type = PARAM_TYPE_OWNED,
    status = PARAM_STATUS_OPTIM,
    bounds = list(a = c(0, 10))
  )
  sm <- SubModel(name = "Test", parameters = params)

  expect_silent(check_parameters_inbounds(sm, values = c(5)))
})

test_that("check_parameters_inbounds errors for out-of-bounds", {
  params <- ParameterObject(
    names = "a",
    idx = 1,
    type = PARAM_TYPE_OWNED,
    status = PARAM_STATUS_OPTIM,
    bounds = list(a = c(0, 10))
  )
  sm <- SubModel(name = "Test", parameters = params)

  expect_error(
    check_parameters_inbounds(sm, values = c(15)),
    class = "err_param_out_of_bounds"
  )
})

# --- print/toString Tests ---

test_that("toString produces readable output", {
  params <- ParameterObject(
    names = c("a", "b"),
    idx = c(1, 2),
    type = c(PARAM_TYPE_OWNED, PARAM_TYPE_OWNED),
    status = c(PARAM_STATUS_OPTIM, PARAM_STATUS_FIXED)
  )
  sm <- SubModel(name = "Test Model", parameters = params)

  result <- toString(sm)
  expect_type(result, "character")
  expect_match(result, "Test Model")
  expect_match(result, "2 parameters")
})

test_that("print returns object invisibly", {
  params <- ParameterObject(
    names = "a",
    idx = 1,
    type = PARAM_TYPE_OWNED,
    status = PARAM_STATUS_OPTIM
  )
  sm <- SubModel(name = "Test", parameters = params)

  expect_output(result <- print(sm))
  expect_identical(result, sm)
})

test_that("print shows parameter information", {
  params <- ParameterObject(
    names = "alpha",
    idx = 1,
    type = PARAM_TYPE_OWNED,
    status = PARAM_STATUS_OPTIM
  )
  sm <- SubModel(name = "Test", parameters = params)

  output <- capture.output(print(sm))
  expect_true(any(grepl("alpha", output)))
})
