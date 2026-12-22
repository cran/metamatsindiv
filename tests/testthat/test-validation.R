# Tests for validation functions
# Note: Internal validation functions use rlang::ensym() and cannot be tested
# directly with literal values. We test them indirectly through the public API.

# --- .check_arg Tests (via ParameterObject) ---

test_that(".check_arg validates argument types through ParameterObject", {
  # Valid types should pass
  expect_silent(
    ParameterObject(
      names = "alpha",
      idx = 1,
      type = PARAM_TYPE_OWNED,
      status = PARAM_STATUS_OPTIM
    )
  )

  # Invalid type for 'names' should fail
  expect_error(
    ParameterObject(
      names = 123,  # Should be character
      idx = 1,
      type = PARAM_TYPE_OWNED,
      status = PARAM_STATUS_OPTIM
    ),
    class = "err_invalid_arg"
  )

  # Invalid type for 'idx' should fail
  expect_error(
    ParameterObject(
      names = "alpha",
      idx = "not_numeric",  # Should be numeric
      type = PARAM_TYPE_OWNED,
      status = PARAM_STATUS_OPTIM
    ),
    class = "err_invalid_arg"
  )
})

# --- .validate_length Tests (via Model API) ---

test_that(".validate_length validates through set_param_bounds", {
  model <- test_model_simple()

  # Valid bounds (length 2)
  expect_silent(set_param_bounds(model, pt = list(alpha = c(0.001, 0.08))))

  # Invalid bounds (length 1 - should be 2)
  expect_error(
    set_param_bounds(model, pt = list(alpha = 0.001)),
    class = "err_param_bounds"
  )
})

# --- .validate_values Tests (via ParameterObject) ---

test_that(".validate_values validates type values in ParameterObject", {
  # Valid type
  expect_silent(
    ParameterObject(
      names = "alpha",
      idx = 1,
      type = PARAM_TYPE_OWNED,
      status = PARAM_STATUS_OPTIM
    )
  )

  # Invalid type value triggers validation error
  expect_error(
    ParameterObject(
      names = "alpha",
      idx = 1,
      type = "invalid_type",
      status = PARAM_STATUS_OPTIM
    ),
    class = "err_validation"
  )
})

# --- .validate_index Tests (via ParameterObject) ---

test_that(".validate_index errors for negative values", {
  expect_error(
    ParameterObject(
      names = "alpha",
      idx = -1,
      type = PARAM_TYPE_OWNED,
      status = PARAM_STATUS_OPTIM
    ),
    class = "err_validation"
  )
})

test_that(".validate_index errors for zero", {
  expect_error(
    ParameterObject(
      names = "alpha",
      idx = 0,
      type = PARAM_TYPE_OWNED,
      status = PARAM_STATUS_OPTIM
    ),
    class = "err_validation"
  )
})

test_that(".validate_index errors for non-integer values", {
  expect_error(
    ParameterObject(
      names = "alpha",
      idx = 1.5,
      type = PARAM_TYPE_OWNED,
      status = PARAM_STATUS_OPTIM
    ),
    class = "err_validation"
  )
})

# --- .validate_parameter_ownership Tests ---

test_that(".validate_parameter_ownership passes for valid ownership", {
  pt_params <- ParameterObject(
    names = c("alpha", "K"),
    idx = c(1, 2),
    type = c(PARAM_TYPE_OWNED, PARAM_TYPE_OWNED),
    status = c(PARAM_STATUS_OPTIM, PARAM_STATUS_FIXED)
  )
  meta_params <- ParameterObject(
    names = c("alpha", "K"),
    idx = c(1, 2),
    type = c(PARAM_TYPE_SHARED, PARAM_TYPE_SHARED),
    status = c(NA, NA)
  )
  diss_params <- ParameterObject(
    names = "mu",
    idx = 3,
    type = PARAM_TYPE_OWNED,
    status = PARAM_STATUS_OPTIM_LOG
  )

  expect_silent(
    .validate_parameter_ownership(pt_params, meta_params, diss_params, n_param = 3)
  )
})

# --- .sanitize_parameter_names Tests ---

test_that(".sanitize_parameter_names preserves shared parameter names", {
  pt <- PTModel_Gompertz_alpha_K(idx = c(1, 2))
  meta <- MetaModel_Gompertz_alpha_K(idx = c(1, 2))  # Same indices = shared params
  meta$parameters$type <- c(alpha = PARAM_TYPE_SHARED, K = PARAM_TYPE_SHARED)
  meta$parameters$status <- c(alpha = NA, K = NA)
  diss <- DissModel_Simple(idx = 3)

  result <- .sanitize_parameter_names(pt, meta, diss)

  # Shared params should have same names (no suffixes)
  expect_equal(result$pt_growth$parameters$names, result$meta_growth$parameters$names)
})

# --- .validate_tumor_data Tests ---

test_that(".validate_tumor_data checks the type of every present column", {
  # The type check indexed the present columns (with dim) by the presence of the three required ones: with dim and a missing column, a non-numeric time was not reported (and R-devel warns of the recycled logical index).
  x <- tibble::tibble(dim = 1, tumor_id = 0L, time = "a")
  res <- .validate_tumor_data(x)
  expect_true("Column `value` must be present" %in% res)
  expect_true("Column `time` must be numeric" %in% res)
})

test_that(".validate_tumor_data accepts valid data with a dim column", {
  x <- tibble::tibble(tumor_id = 0L, time = 0, value = 1e6, dim = 1)
  expect_no_warning(res <- .validate_tumor_data(x))
  expect_true(res)
})
