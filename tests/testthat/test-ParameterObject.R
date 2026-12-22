# Tests for ParameterObject class

# --- Constructor Tests ---

test_that("ParameterObject creates valid single parameter object", {
  po <- ParameterObject(
    names = "alpha",
    idx = 1,
    type = PARAM_TYPE_OWNED,
    status = PARAM_STATUS_OPTIM
  )

  expect_s3_class(po, "ParameterObject")
  expect_equal(po$number, 1)
  expect_equal(po$names, "alpha")
  expect_equal(po$idx, c(alpha = 1))
  expect_equal(po$type, c(alpha = PARAM_TYPE_OWNED))
  expect_equal(po$status, c(alpha = PARAM_STATUS_OPTIM))
})

test_that("ParameterObject creates valid multi-parameter object", {
  po <- ParameterObject(
    names = c("alpha", "K"),
    idx = c(1, 2),
    type = c(PARAM_TYPE_OWNED, PARAM_TYPE_OWNED),
    status = c(PARAM_STATUS_OPTIM, PARAM_STATUS_FIXED)
  )

  expect_s3_class(po, "ParameterObject")
  expect_equal(po$number, 2)
  expect_equal(po$names, c("alpha", "K"))
  expect_equal(po$idx, c(alpha = 1, K = 2))
})

test_that("ParameterObject handles all status types", {
  po <- ParameterObject(
    names = c("a", "b", "c"),
    idx = c(1, 2, 3),
    type = rep(PARAM_TYPE_OWNED, 3),
    status = c(PARAM_STATUS_FIXED, PARAM_STATUS_OPTIM, PARAM_STATUS_OPTIM_LOG)
  )

  expect_equal(po$status, c(a = PARAM_STATUS_FIXED, b = PARAM_STATUS_OPTIM, c = PARAM_STATUS_OPTIM_LOG))
})

test_that("ParameterObject accepts bounds for optimizable parameters", {
  po <- ParameterObject(
    names = c("mu", "gamma"),
    idx = c(1, 2),
    type = c(PARAM_TYPE_OWNED, PARAM_TYPE_OWNED),
    status = c(PARAM_STATUS_OPTIM_LOG, PARAM_STATUS_OPTIM),
    bounds = list(mu = c(1e-15, 1e-5), gamma = c(0, 1))
  )

  expect_equal(po$bounds$lower["mu"], c(mu = 1e-15))
  expect_equal(po$bounds$upper["mu"], c(mu = 1e-5))
  expect_equal(po$bounds$lower["gamma"], c(gamma = 0))
  expect_equal(po$bounds$upper["gamma"], c(gamma = 1))
})

test_that("ParameterObject sets Inf bounds for unbounded optimizable parameters", {
  po <- ParameterObject(
    names = "alpha",
    idx = 1,
    type = PARAM_TYPE_OWNED,
    status = PARAM_STATUS_OPTIM
  )

  expect_equal(po$bounds$lower["alpha"], c(alpha = -Inf))
  expect_equal(po$bounds$upper["alpha"], c(alpha = Inf))
})

test_that("ParameterObject sets NA bounds for fixed parameters", {
  po <- ParameterObject(
    names = "K",
    idx = 1,
    type = PARAM_TYPE_OWNED,
    status = PARAM_STATUS_FIXED
  )

  expect_true(is.na(po$bounds$lower["K"]))
  expect_true(is.na(po$bounds$upper["K"]))
})

# --- Validation Error Tests ---

test_that("ParameterObject rejects duplicate parameter names", {
  expect_error(
    ParameterObject(
      names = c("alpha", "alpha"),
      idx = c(1, 2),
      type = c(PARAM_TYPE_OWNED, PARAM_TYPE_OWNED),
      status = c(PARAM_STATUS_OPTIM, PARAM_STATUS_OPTIM)
    ),
    class = "err_param_duplicate_names"
  )
})

test_that("ParameterObject rejects reserved suffix .pt", {
  expect_error(
    ParameterObject(
      names = "alpha.pt",
      idx = 1,
      type = PARAM_TYPE_OWNED,
      status = PARAM_STATUS_OPTIM
    ),
    class = "err_param_reserved_suffix"
  )
})

test_that("ParameterObject rejects reserved suffix .meta", {
  expect_error(
    ParameterObject(
      names = "alpha.meta",
      idx = 1,
      type = PARAM_TYPE_OWNED,
      status = PARAM_STATUS_OPTIM
    ),
    class = "err_param_reserved_suffix"
  )
})

test_that("ParameterObject rejects reserved suffix .diss", {
  expect_error(
    ParameterObject(
      names = "alpha.diss",
      idx = 1,
      type = PARAM_TYPE_OWNED,
      status = PARAM_STATUS_OPTIM
    ),
    class = "err_param_reserved_suffix"
  )
})

test_that("ParameterObject requires NA status for shared parameters", {
  expect_error(
    ParameterObject(
      names = "alpha",
      idx = 1,
      type = PARAM_TYPE_SHARED,
      status = PARAM_STATUS_OPTIM
    ),
    class = "err_param_shared_status"
  )
})

test_that("ParameterObject rejects NA status for owned parameters", {
  expect_error(
    ParameterObject(
      names = "alpha",
      idx = 1,
      type = PARAM_TYPE_OWNED,
      status = NA
    ),
    class = "err_param_owned_status"
  )
})

test_that("ParameterObject rejects invalid status values", {
  expect_error(
    ParameterObject(
      names = "alpha",
      idx = 1,
      type = PARAM_TYPE_OWNED,
      status = "invalid_status"
    ),
    class = "err_param_invalid_status"
  )
})

test_that("ParameterObject rejects bounds for non-optimizable parameters", {
  expect_error(
    ParameterObject(
      names = "K",
      idx = 1,
      type = PARAM_TYPE_OWNED,
      status = PARAM_STATUS_FIXED,
      bounds = list(K = c(0, 1e15))
    ),
    class = "err_validation"
  )
})

test_that("ParameterObject rejects bounds with wrong format", {
  expect_error(
    ParameterObject(
      names = "alpha",
      idx = 1,
      type = PARAM_TYPE_OWNED,
      status = PARAM_STATUS_OPTIM,
      bounds = list(alpha = c(1))  # should be length 2
    ),
    class = "err_validation"
  )
})

test_that("ParameterObject rejects bounds with inverted order", {
  expect_error(
    ParameterObject(
      names = "alpha",
      idx = 1,
      type = PARAM_TYPE_OWNED,
      status = PARAM_STATUS_OPTIM,
      bounds = list(alpha = c(1, 0))  # lower > upper
    ),
    class = "err_validation"
  )
})

# --- Shared Parameter Tests ---

test_that("ParameterObject creates valid shared parameter", {
  po <- ParameterObject(
    names = c("alpha", "K"),
    idx = c(1, 2),
    type = c(PARAM_TYPE_SHARED, PARAM_TYPE_OWNED),
    status = c(NA, PARAM_STATUS_FIXED)
  )

  expect_equal(po$type, c(alpha = PARAM_TYPE_SHARED, K = PARAM_TYPE_OWNED))
  expect_true(is.na(po$status["alpha"]))
})

# --- get_parameters() Tests ---

test_that("get_parameters returns all parameters by default", {
  po <- ParameterObject(
    names = c("alpha", "K"),
    idx = c(1, 2),
    type = c(PARAM_TYPE_SHARED, PARAM_TYPE_OWNED),
    status = c(NA, PARAM_STATUS_FIXED)
  )

  expect_equal(get_parameters(po), c("alpha", "K"))
})

test_that("get_parameters filters by type", {
  po <- ParameterObject(
    names = c("alpha", "K"),
    idx = c(1, 2),
    type = c(PARAM_TYPE_SHARED, PARAM_TYPE_OWNED),
    status = c(NA, PARAM_STATUS_FIXED)
  )

  expect_equal(get_parameters(po, type = PARAM_TYPE_OWNED), "K")
  expect_equal(get_parameters(po, type = PARAM_TYPE_SHARED), "alpha")
})

# --- get_param_idx() Tests ---

test_that("get_param_idx returns correct indices", {
  po <- ParameterObject(
    names = c("alpha", "K"),
    idx = c(3, 5),
    type = c(PARAM_TYPE_OWNED, PARAM_TYPE_OWNED),
    status = c(PARAM_STATUS_OPTIM, PARAM_STATUS_FIXED)
  )

  expect_equal(get_param_idx(po), c(alpha = 3, K = 5))
})

# --- get_idx_optim() Tests ---

test_that("get_idx_optim returns indices of optimizable parameters", {
  po <- ParameterObject(
    names = c("alpha", "K", "mu"),
    idx = c(1, 2, 3),
    type = rep(PARAM_TYPE_OWNED, 3),
    status = c(PARAM_STATUS_OPTIM, PARAM_STATUS_FIXED, PARAM_STATUS_OPTIM_LOG)
  )

  result <- get_idx_optim(po)
  expect_equal(result, c(alpha = 1, mu = 3))
})

test_that("get_idx_optim returns empty for all fixed parameters", {
  po <- ParameterObject(
    names = c("alpha", "K"),
    idx = c(1, 2),
    type = c(PARAM_TYPE_OWNED, PARAM_TYPE_OWNED),
    status = c(PARAM_STATUS_FIXED, PARAM_STATUS_FIXED)
  )

  result <- get_idx_optim(po)
  expect_length(result, 0)
})

# --- get_idx_optim_log() Tests ---

test_that("get_idx_optim_log returns only log-scale optimizable indices", {
  po <- ParameterObject(
    names = c("alpha", "K", "mu"),
    idx = c(1, 2, 3),
    type = rep(PARAM_TYPE_OWNED, 3),
    status = c(PARAM_STATUS_OPTIM, PARAM_STATUS_FIXED, PARAM_STATUS_OPTIM_LOG)
  )

  result <- get_idx_optim_log(po)
  expect_equal(result, c(mu = 3))
})

# --- get_param_bounds() Tests ---

test_that("get_param_bounds returns correct bounds", {
  po <- ParameterObject(
    names = c("mu", "gamma"),
    idx = c(1, 2),
    type = c(PARAM_TYPE_OWNED, PARAM_TYPE_OWNED),
    status = c(PARAM_STATUS_OPTIM_LOG, PARAM_STATUS_OPTIM),
    bounds = list(mu = c(1e-15, 1e-5), gamma = c(0, 1))
  )

  bounds <- get_param_bounds(po)
  expect_equal(bounds$lower, c(mu = 1e-15, gamma = 0))
  expect_equal(bounds$upper, c(mu = 1e-5, gamma = 1))
  expect_equal(bounds$idx, c(mu = 1, gamma = 2))
})

test_that("get_param_bounds with optim_transform applies log transform", {
  po <- ParameterObject(
    names = c("mu", "gamma"),
    idx = c(1, 2),
    type = c(PARAM_TYPE_OWNED, PARAM_TYPE_OWNED),
    status = c(PARAM_STATUS_OPTIM_LOG, PARAM_STATUS_OPTIM),
    bounds = list(mu = c(1e-15, 1e-5), gamma = c(0.1, 1))
  )

  bounds <- get_param_bounds(po, optim_transform = TRUE)
  expect_equal(bounds$lower["mu"], log(1e-15), ignore_attr = TRUE)
  expect_equal(bounds$upper["mu"], log(1e-5), ignore_attr = TRUE)
  # gamma is OPTIM (not OPTIM_LOG), so bounds are unchanged
  expect_equal(bounds$lower["gamma"], 0.1, ignore_attr = TRUE)
  expect_equal(bounds$upper["gamma"], 1, ignore_attr = TRUE)
})

test_that("get_param_bounds excludes fixed parameters", {
  po <- ParameterObject(
    names = c("alpha", "K"),
    idx = c(1, 2),
    type = c(PARAM_TYPE_OWNED, PARAM_TYPE_OWNED),
    status = c(PARAM_STATUS_OPTIM, PARAM_STATUS_FIXED)
  )

  bounds <- get_param_bounds(po)
  expect_equal(names(bounds$lower), "alpha")
  expect_equal(names(bounds$upper), "alpha")
})

# --- set_param_optim() Tests ---

test_that("set_param_optim changes parameter status", {
  po <- ParameterObject(
    names = c("alpha", "K"),
    idx = c(1, 2),
    type = c(PARAM_TYPE_OWNED, PARAM_TYPE_OWNED),
    status = c(PARAM_STATUS_OPTIM, PARAM_STATUS_FIXED)
  )

  po <- set_param_optim(po, alpha = "fixed", K = "optim")

  expect_equal(po$status["alpha"], c(alpha = PARAM_STATUS_FIXED))
  expect_equal(po$status["K"], c(K = PARAM_STATUS_OPTIM))
})

test_that("set_param_optim clears bounds when setting to fixed", {
  po <- ParameterObject(
    names = "alpha",
    idx = 1,
    type = PARAM_TYPE_OWNED,
    status = PARAM_STATUS_OPTIM,
    bounds = list(alpha = c(0, 1))
  )

  po <- set_param_optim(po, alpha = "fixed")

  expect_true(is.na(po$bounds$lower["alpha"]))
  expect_true(is.na(po$bounds$upper["alpha"]))
})

test_that("set_param_optim sets Inf bounds when changing to optim", {
  po <- ParameterObject(
    names = "K",
    idx = 1,
    type = PARAM_TYPE_OWNED,
    status = PARAM_STATUS_FIXED
  )

  po <- set_param_optim(po, K = "optim")

  expect_equal(po$bounds$lower["K"], c(K = -Inf))
  expect_equal(po$bounds$upper["K"], c(K = Inf))
})

test_that("set_param_optim rejects invalid parameter names", {
  po <- ParameterObject(
    names = "alpha",
    idx = 1,
    type = PARAM_TYPE_OWNED,
    status = PARAM_STATUS_OPTIM
  )

  expect_error(
    set_param_optim(po, nonexistent = "fixed"),
    class = "err_param_not_found"
  )
})

test_that("set_param_optim rejects optimizing shared parameters", {
  po <- ParameterObject(
    names = "alpha",
    idx = 1,
    type = PARAM_TYPE_SHARED,
    status = NA
  )

  expect_error(
    set_param_optim(po, alpha = "optim"),
    class = "err_param_shared_optim"
  )
})

# --- set_param_bounds() Tests ---

test_that("set_param_bounds updates bounds correctly", {
  po <- ParameterObject(
    names = "alpha",
    idx = 1,
    type = PARAM_TYPE_OWNED,
    status = PARAM_STATUS_OPTIM
  )

  po <- set_param_bounds(po, alpha = c(0, 1))

  expect_equal(po$bounds$lower["alpha"], c(alpha = 0))
  expect_equal(po$bounds$upper["alpha"], c(alpha = 1))
})

test_that("set_param_bounds rejects non-optimizable parameters", {
  po <- ParameterObject(
    names = "K",
    idx = 1,
    type = PARAM_TYPE_OWNED,
    status = PARAM_STATUS_FIXED
  )

  expect_error(
    set_param_bounds(po, K = c(0, 1e15)),
    class = "err_param_bounds"
  )
})

test_that("set_param_bounds rejects invalid format", {
  po <- ParameterObject(
    names = "alpha",
    idx = 1,
    type = PARAM_TYPE_OWNED,
    status = PARAM_STATUS_OPTIM
  )

  expect_error(
    set_param_bounds(po, alpha = c(1)),  # wrong length
    class = "err_param_bounds"
  )
})

# --- check_parameters_inbounds() Tests ---

test_that("check_parameters_inbounds passes for valid values", {
  po <- ParameterObject(
    names = "alpha",
    idx = 1,
    type = PARAM_TYPE_OWNED,
    status = PARAM_STATUS_OPTIM,
    bounds = list(alpha = c(0, 1))
  )

  expect_silent(check_parameters_inbounds(po, values = c(0.5)))
})

test_that("check_parameters_inbounds errors for out-of-bounds values", {
  po <- ParameterObject(
    names = "alpha",
    idx = 1,
    type = PARAM_TYPE_OWNED,
    status = PARAM_STATUS_OPTIM,
    bounds = list(alpha = c(0, 1))
  )

  expect_error(
    check_parameters_inbounds(po, values = c(2)),
    class = "err_param_out_of_bounds"
  )
})

test_that("check_parameters_inbounds checks boundary values", {
  po <- ParameterObject(
    names = "alpha",
    idx = 1,
    type = PARAM_TYPE_OWNED,
    status = PARAM_STATUS_OPTIM,
    bounds = list(alpha = c(0, 1))
  )

  # At boundaries should pass
  expect_silent(check_parameters_inbounds(po, values = c(0)))
  expect_silent(check_parameters_inbounds(po, values = c(1)))
})

# --- print/toString Tests ---

test_that("toString produces readable output", {
  po <- ParameterObject(
    names = c("alpha", "K"),
    idx = c(1, 2),
    type = c(PARAM_TYPE_OWNED, PARAM_TYPE_OWNED),
    status = c(PARAM_STATUS_OPTIM, PARAM_STATUS_FIXED)
  )

  result <- toString(po)
  expect_type(result, "character")
  expect_match(result, "alpha")
  expect_match(result, "K")
})

test_that("print returns object invisibly", {
  po <- ParameterObject(
    names = "alpha",
    idx = 1,
    type = PARAM_TYPE_OWNED,
    status = PARAM_STATUS_OPTIM
  )

  expect_output(result <- print(po))
  expect_identical(result, po)
})

test_that("as.character shows shared parameters correctly", {
  po <- ParameterObject(
    names = "alpha",
    idx = 1,
    type = PARAM_TYPE_SHARED,
    status = NA
  )

  result <- as.character(po)
  expect_match(result, "shared")
})

test_that("as.character shows bounds for optimizable parameters", {
  po <- ParameterObject(
    names = "alpha",
    idx = 1,
    type = PARAM_TYPE_OWNED,
    status = PARAM_STATUS_OPTIM,
    bounds = list(alpha = c(0, 1))
  )

  result <- as.character(po)
  expect_match(result, "0")
  expect_match(result, "1")
})

# --- Logit/Probit Transform Tests ---

test_that("ParameterObject accepts optim.logit status with finite bounds", {
  po <- ParameterObject(
    names = "p",
    idx = 1,
    type = PARAM_TYPE_OWNED,
    status = PARAM_STATUS_OPTIM_LOGIT,
    bounds = list(p = c(0.1, 0.9))
  )

  expect_equal(po$status["p"], c(p = PARAM_STATUS_OPTIM_LOGIT))
  expect_equal(po$bounds$lower["p"], c(p = 0.1))
  expect_equal(po$bounds$upper["p"], c(p = 0.9))
})

test_that("ParameterObject accepts optim.probit status with finite bounds", {
  po <- ParameterObject(
    names = "p",
    idx = 1,
    type = PARAM_TYPE_OWNED,
    status = PARAM_STATUS_OPTIM_PROBIT,
    bounds = list(p = c(0, 1))
  )

  expect_equal(po$status["p"], c(p = PARAM_STATUS_OPTIM_PROBIT))
  expect_equal(po$bounds$lower["p"], c(p = 0))
  expect_equal(po$bounds$upper["p"], c(p = 1))
})

test_that("ParameterObject rejects optim.logit without bounds", {
  expect_error(
    ParameterObject(
      names = "p",
      idx = 1,
      type = PARAM_TYPE_OWNED,
      status = PARAM_STATUS_OPTIM_LOGIT
    ),
    class = "err_param_transform_bounds"
  )
})

test_that("ParameterObject rejects optim.probit without bounds", {
  expect_error(
    ParameterObject(
      names = "p",
      idx = 1,
      type = PARAM_TYPE_OWNED,
      status = PARAM_STATUS_OPTIM_PROBIT
    ),
    class = "err_param_transform_bounds"
  )
})

test_that("ParameterObject rejects optim.logit with infinite lower bound", {
  expect_error(
    ParameterObject(
      names = "p",
      idx = 1,
      type = PARAM_TYPE_OWNED,
      status = PARAM_STATUS_OPTIM_LOGIT,
      bounds = list(p = c(-Inf, 1))
    ),
    class = "err_param_transform_bounds"
  )
})

test_that("ParameterObject rejects optim.logit with infinite upper bound", {
  expect_error(
    ParameterObject(
      names = "p",
      idx = 1,
      type = PARAM_TYPE_OWNED,
      status = PARAM_STATUS_OPTIM_LOGIT,
      bounds = list(p = c(0, Inf))
    ),
    class = "err_param_transform_bounds"
  )
})

test_that("get_idx_optim_logit returns correct indices", {
  po <- ParameterObject(
    names = c("a", "b", "c"),
    idx = c(1, 2, 3),
    type = rep(PARAM_TYPE_OWNED, 3),
    status = c(PARAM_STATUS_OPTIM, PARAM_STATUS_OPTIM_LOGIT, PARAM_STATUS_FIXED),
    bounds = list(b = c(0, 1))
  )

  expect_equal(get_idx_optim_logit(po), c(b = 2))
})

test_that("get_idx_optim_probit returns correct indices", {
  po <- ParameterObject(
    names = c("a", "b", "c"),
    idx = c(1, 2, 3),
    type = rep(PARAM_TYPE_OWNED, 3),
    status = c(PARAM_STATUS_OPTIM, PARAM_STATUS_OPTIM_PROBIT, PARAM_STATUS_FIXED),
    bounds = list(b = c(0, 1))
  )

  expect_equal(get_idx_optim_probit(po), c(b = 2))
})

test_that("get_idx_optim includes logit/probit parameters", {
  po <- ParameterObject(
    names = c("a", "b", "c", "d"),
    idx = c(1, 2, 3, 4),
    type = rep(PARAM_TYPE_OWNED, 4),
    status = c(PARAM_STATUS_OPTIM, PARAM_STATUS_OPTIM_LOGIT, PARAM_STATUS_OPTIM_PROBIT, PARAM_STATUS_FIXED),
    bounds = list(b = c(0, 1), c = c(0.1, 0.9))
  )

  result <- get_idx_optim(po)
  expect_equal(result, c(a = 1, b = 2, c = 3))
})

test_that("get_param_bounds returns -Inf/Inf for logit params with optim_transform", {
  po <- ParameterObject(
    names = "p",
    idx = 1,
    type = PARAM_TYPE_OWNED,
    status = PARAM_STATUS_OPTIM_LOGIT,
    bounds = list(p = c(0.1, 0.9))
  )

  # Without transform: original bounds
  bounds_natural <- get_param_bounds(po, optim_transform = FALSE)
  expect_equal(bounds_natural$lower["p"], c(p = 0.1))
  expect_equal(bounds_natural$upper["p"], c(p = 0.9))

  # With transform: unbounded
  bounds_optim <- get_param_bounds(po, optim_transform = TRUE)
  expect_equal(bounds_optim$lower["p"], c(p = -Inf))
  expect_equal(bounds_optim$upper["p"], c(p = Inf))
})

test_that("get_param_bounds returns -Inf/Inf for probit params with optim_transform", {
  po <- ParameterObject(
    names = "p",
    idx = 1,
    type = PARAM_TYPE_OWNED,
    status = PARAM_STATUS_OPTIM_PROBIT,
    bounds = list(p = c(0.2, 0.8))
  )

  # Without transform: original bounds
  bounds_natural <- get_param_bounds(po, optim_transform = FALSE)
  expect_equal(bounds_natural$lower["p"], c(p = 0.2))
  expect_equal(bounds_natural$upper["p"], c(p = 0.8))

  # With transform: unbounded
  bounds_optim <- get_param_bounds(po, optim_transform = TRUE)
  expect_equal(bounds_optim$lower["p"], c(p = -Inf))
  expect_equal(bounds_optim$upper["p"], c(p = Inf))
})

test_that("set_param_optim accepts logit status when bounds exist", {
  po <- ParameterObject(
    names = "p",
    idx = 1,
    type = PARAM_TYPE_OWNED,
    status = PARAM_STATUS_OPTIM,
    bounds = list(p = c(0.1, 0.9))
  )

  po <- set_param_optim(po, p = "optim.logit")
  expect_equal(po$status["p"], c(p = PARAM_STATUS_OPTIM_LOGIT))
})

test_that("set_param_optim rejects logit status when no bounds", {
  po <- ParameterObject(
    names = "p",
    idx = 1,
    type = PARAM_TYPE_OWNED,
    status = PARAM_STATUS_OPTIM
  )
  # Bounds are -Inf to Inf by default

  expect_error(
    set_param_optim(po, p = "optim.logit"),
    class = "err_param_transform_bounds"
  )
})

test_that("as.character shows logit/probit status correctly", {
  po <- ParameterObject(
    names = c("a", "b"),
    idx = c(1, 2),
    type = rep(PARAM_TYPE_OWNED, 2),
    status = c(PARAM_STATUS_OPTIM_LOGIT, PARAM_STATUS_OPTIM_PROBIT),
    bounds = list(a = c(0, 1), b = c(0.1, 0.9))
  )

  result <- as.character(po)
  expect_match(result[1], "optim.logit")
  expect_match(result[2], "optim.probit")
})

# --- Transform Function Tests ---

test_that("logit transform roundtrip preserves values", {
  a <- 0.1
  b <- 0.9
  x <- 0.5

  transformed <- .logit_transform(x, a, b)
  recovered <- .inv_logit_transform(transformed, a, b)

  expect_equal(recovered, x, tolerance = 1e-10)
})

test_that("probit transform roundtrip preserves values", {
  a <- 0.2
  b <- 0.8
  x <- 0.5

  transformed <- .probit_transform(x, a, b)
  recovered <- .inv_probit_transform(transformed, a, b)

  expect_equal(recovered, x, tolerance = 1e-10)
})

test_that("logit transform maps midpoint to zero", {
  a <- 0
  b <- 1
  mid <- (a + b) / 2

  expect_equal(.logit_transform(mid, a, b), 0)
})

test_that("probit transform maps midpoint to zero", {
  a <- 0
  b <- 1
  mid <- (a + b) / 2

  expect_equal(.probit_transform(mid, a, b), 0)
})

test_that("logit transform maps boundaries correctly", {
  a <- 0.1
  b <- 0.9

  # Near lower bound -> large negative
  expect_lt(.logit_transform(a + 0.01, a, b), -2)
  # Near upper bound -> large positive
  expect_gt(.logit_transform(b - 0.01, a, b), 2)
})

test_that("inv_logit transform constrains to bounds", {
  a <- 0.1
  b <- 0.9

  # Large negative -> close to a (within numerical precision)
  result_low <- .inv_logit_transform(-10, a, b)
  expect_gte(result_low, a)
  expect_lt(result_low, a + 0.001)

  # Large positive -> close to b (within numerical precision)
  result_high <- .inv_logit_transform(10, a, b)
  expect_lte(result_high, b)
  expect_gt(result_high, b - 0.001)
})
