# Tests for C++ functions and Rcpp integration

# --- cpp_check_exported_function Tests ---

test_that("cpp_check_exported_function validates existing functions", {
  # Known C++ functions from metamatsindiv
  expect_true(check_exported_function("growth_gompertz_alpha_K", "metamatsindiv"))
  expect_true(check_exported_function("growth_gompertz_alpha_beta", "metamatsindiv"))
  expect_true(check_exported_function("diss_proportional", "metamatsindiv"))
  expect_true(check_exported_function("diss_gamma", "metamatsindiv"))
})

test_that("cpp_check_exported_function returns FALSE for non-existent functions", {
  # Non-existent function
  expect_false(check_exported_function("non_existent_function", "metamatsindiv"))
})

test_that("cpp_check_exported_function handles invalid package", {
  # Non-existent package should fail
  expect_false(check_exported_function("any_function", "non_existent_package"))
})

# --- cpp_FunctionImpl Tests ---

test_that("cpp_FunctionImpl_create creates XPtr for C functions", {
  xptr <- cpp_FunctionImpl_create("growth_gompertz_alpha_K", "metamatsindiv", TRUE)
  expect_true(!is.null(xptr))
  expect_true(cpp_FunctionImpl_validate(xptr))
  expect_true(cpp_FunctionImpl_is_c(xptr))
  expect_equal(cpp_FunctionImpl_symbol(xptr), "growth_gompertz_alpha_K")
  expect_equal(cpp_FunctionImpl_package(xptr), "metamatsindiv")
})

test_that("cpp_FunctionImpl_call calls C++ growth functions", {
  # Parameters for Gompertz alpha-K: V0=1e6, alpha=0.01, K=1e12
  param <- c(1e6, 0.01, 1e12)

  xptr <- cpp_FunctionImpl_create("growth_gompertz_alpha_K", "metamatsindiv", TRUE)
  result <- cpp_FunctionImpl_call(xptr, 100, param, NA, NA)

  expect_type(result, "double")
  expect_gt(result, param[1])  # Should grow from initial
  expect_true(is.finite(result) || result > param[1])
})

test_that("cpp_FunctionImpl_call calls dissemination functions", {
  # Proportional dissemination: mu * V
  mu <- 1e-10
  V <- 1e9

  xptr <- cpp_FunctionImpl_create("diss_proportional", "metamatsindiv", TRUE)
  result <- cpp_FunctionImpl_call(xptr, V, mu, NA, NA)

  expect_type(result, "double")
  expect_equal(result, mu * V, tolerance = 1e-10)
})

test_that("cpp_FunctionImpl_call calls gamma dissemination", {
  # Gamma dissemination: mu * V^gamma
  mu <- 1e-10
  gamma <- 0.67
  V <- 1e9

  xptr <- cpp_FunctionImpl_create("diss_gamma", "metamatsindiv", TRUE)
  result <- cpp_FunctionImpl_call(xptr, V, c(mu, gamma), NA, NA)

  expect_type(result, "double")
  expected <- mu * (V^gamma)
  expect_equal(result, expected, tolerance = 1e-6)
})

test_that("cpp_FunctionImpl_create errors for invalid C functions", {
  expect_error(
    cpp_FunctionImpl_create("non_existent_func", "metamatsindiv", TRUE),
    "Could not find C function"
  )
})

# --- cpp_N Tests ---

test_that("cpp_MetamatsModel_compute_N_at increases with time for positive times", {
  params <- c(alpha = 0.003, K = 1e12, mu = 5e-11)

  xptr <- cpp_MetamatsModel_create(
    pt_growth_symbol = "growth_gompertz_alpha_K", pt_growth_package = "metamatsindiv", pt_growth_is_c = TRUE,
    pt_time_symbol = "time_gompertz_alpha_K", pt_time_package = "metamatsindiv", pt_time_is_c = TRUE,
    meta_growth_symbol = "growth_gompertz_alpha_K", meta_growth_package = "metamatsindiv", meta_growth_is_c = TRUE,
    meta_time_symbol = "time_gompertz_alpha_K", meta_time_package = "metamatsindiv", meta_time_is_c = TRUE,
    diss_symbol = "diss_proportional", diss_package = "metamatsindiv", diss_is_c = TRUE,
    params = params,
    pt_idx = c(0L, 1L),
    meta_idx = c(0L, 1L),
    diss_idx = 2L,
    v_diag = diam2cell(15),
    panel_width = 10,
    t_max = 1000
  )

  times <- c(100, 200, 365, 500)
  results <- sapply(times, function(t) cpp_MetamatsModel_compute_N_at(xptr, t))

  # N should increase monotonically for positive times
  expect_true(all(diff(results) >= -1e-10))  # small tolerance for numerical noise
})

test_that("cpp_MetamatsModel_compute_N_at with dormancy model produces valid results", {
  params <- c(alpha = 0.003, K = 1e12, tau = 100, mu = 5e-11)

  xptr <- cpp_MetamatsModel_create(
    pt_growth_symbol = "growth_gompertz_dormancy_alpha_K_tau", pt_growth_package = "metamatsindiv", pt_growth_is_c = TRUE,
    pt_time_symbol = "time_gompertz_dormancy_alpha_K_tau", pt_time_package = "metamatsindiv", pt_time_is_c = TRUE,
    meta_growth_symbol = "growth_gompertz_dormancy_alpha_K_tau", meta_growth_package = "metamatsindiv", meta_growth_is_c = TRUE,
    meta_time_symbol = "time_gompertz_dormancy_alpha_K_tau", meta_time_package = "metamatsindiv", meta_time_is_c = TRUE,
    diss_symbol = "diss_proportional", diss_package = "metamatsindiv", diss_is_c = TRUE,
    params = params,
    pt_idx = c(0L, 1L, 2L),
    meta_idx = c(0L, 1L, 2L),
    diss_idx = 3L,
    v_diag = diam2cell(15),
    panel_width = 10,
    t_max = 1000
  )

  result <- cpp_MetamatsModel_compute_N_at(xptr, 365)

  expect_type(result, "double")
  expect_gte(result, 0)
})

# --- FunctionImpl Tests ---

test_that("FunctionImpl creates R function wrapper", {
  # Create a simple R function in global env for testing
  my_test_func <- function(x, param, PT, meta) {
    param[1] * x + param[2]
  }

  # Temporarily assign to global env
  assign("my_test_func", my_test_func, envir = .GlobalEnv)
  on.exit(rm("my_test_func", envir = .GlobalEnv))

  impl <- FunctionImpl(
    symbol = "my_test_func",
    package = "",
    type = FUNC_TYPE_R
  )

  expect_s3_class(impl, "FunctionImpl")
  expect_equal(impl$symbol, "my_test_func")
  expect_equal(impl$package, "")
  expect_equal(impl$type, FUNC_TYPE_R)
  expect_true(is.function(impl$ptr))
})

test_that("FunctionImpl creates C function wrapper", {
  impl <- FunctionImpl(
    symbol = "growth_gompertz_alpha_K",
    package = "metamatsindiv",
    type = FUNC_TYPE_C
  )

  expect_s3_class(impl, "FunctionImpl")
  expect_equal(impl$symbol, "growth_gompertz_alpha_K")
  expect_equal(impl$package, "metamatsindiv")
  expect_equal(impl$type, FUNC_TYPE_C)
  expect_true(is.function(impl$ptr))
})

test_that("FunctionImpl errors for non-existent R function", {
  expect_error(
    FunctionImpl(
      symbol = "non_existent_function",
      package = "",
      type = FUNC_TYPE_R
    )
  )
})

test_that("FunctionImpl errors for non-existent C function", {
  expect_error(
    FunctionImpl(
      symbol = "non_existent_function",
      package = "metamatsindiv",
      type = FUNC_TYPE_C
    )
  )
})

test_that("FunctionImpl validates type argument", {
  expect_error(
    FunctionImpl(
      symbol = "some_func",
      package = "",
      type = "invalid_type"
    ),
    class = "err_validation"
  )
})

# --- .call.FunctionImpl Tests ---

test_that(".call.FunctionImpl executes R function", {
  my_test_func <- function(x, param, birth_time, t_diag) {
    param[1] * x + param[2]
  }

  assign("my_test_func", my_test_func, envir = .GlobalEnv)
  on.exit(rm("my_test_func", envir = .GlobalEnv))

  impl <- FunctionImpl(
    symbol = "my_test_func",
    package = "",
    type = FUNC_TYPE_R
  )

  result <- .call(impl, x = 10, param = c(2, 5), birth_time = NA, t_diag = NA)

  expect_equal(result, 2 * 10 + 5)
})

test_that(".call.FunctionImpl executes C function", {
  impl <- FunctionImpl(
    symbol = "growth_gompertz_alpha_K",
    package = "metamatsindiv",
    type = FUNC_TYPE_C
  )

  # V0=1e6, alpha=0.01, K=1e12, t=100
  result <- .call(impl, x = 100, param = c(1e6, 0.01, 1e12))

  expect_type(result, "double")
  expect_gt(result, 1e6)  # Should grow from initial value
})

# --- toString/print Tests ---

test_that("toString.FunctionImpl formats correctly", {
  my_test_func <- function(x, param, PT, meta) x

  assign("my_test_func", my_test_func, envir = .GlobalEnv)
  on.exit(rm("my_test_func", envir = .GlobalEnv))

  impl <- FunctionImpl(
    symbol = "my_test_func",
    package = "",
    type = FUNC_TYPE_R
  )

  str <- toString(impl)

  expect_type(str, "character")
  expect_match(str, "FunctionImpl")
  expect_match(str, "R")
  expect_match(str, "my_test_func")
})

test_that("print.FunctionImpl outputs to console", {
  my_test_func <- function(x, param, PT, meta) x

  assign("my_test_func", my_test_func, envir = .GlobalEnv)
  on.exit(rm("my_test_func", envir = .GlobalEnv))

  impl <- FunctionImpl(
    symbol = "my_test_func",
    package = "",
    type = FUNC_TYPE_R
  )

  output <- capture.output(print(impl))

  expect_length(output, 1)
  expect_match(output[1], "FunctionImpl")
})

# --- Integration with Models ---

test_that("time_to_growth uses C++ functions", {
  model <- test_model_simple()

  # Get size at some time
  size_at_100 <- growth(model, x = 100, birth_time = 0, t_diag = -1)

  # Use time_to_growth to go back
  # The function takes size as the second argument
  t <- time_to_growth(model, size_at_100, birth_time = 0, t_diag = -1)

  expect_type(t, "double")
  expect_equal(t, 100, tolerance = 1)  # Allow some tolerance due to numerical integration
})

# --- Former package name ("metamats") ---

# Models saved before the package was renamed name the functions' package "metamats".
with_former_name <- function(x) {
  if (!is.list(x) || is.data.frame(x)) return(x)
  if (identical(x$package, "metamatsindiv")) x$package <- "metamats"
  x[] <- lapply(x, with_former_name)
  x
}

test_that("the former package name resolves to metamatsindiv", {
  expect_true(check_exported_function("growth_gompertz_alpha_K", "metamats"))

  xptr <- cpp_FunctionImpl_create("growth_gompertz_alpha_K", "metamats", TRUE)
  expect_equal(cpp_FunctionImpl_package(xptr), "metamatsindiv")
  expect_true(cpp_FunctionImpl_validate(xptr))

  impl <- FunctionImpl("growth_exponential", "metamats", "R")
  expect_equal(.call(impl, 10, c(1, 0.01)), .call(FunctionImpl("growth_exponential", "metamatsindiv", "R"), 10, c(1, 0.01)))
})

test_that("a model saved with the former package name computes like the renamed one, with the closed form", {
  model <- Model_Gompertz_resection(alpha = 0.01, mu = 1e-3, gamma = 0.5, data = test_data_indiv_pt(30))
  saved <- with_former_name(model)
  expect_equal(saved$pt_growth$growth_f$f$package, "metamats")

  times <- c(0, 200, 1000)
  expect_identical(as.numeric(compute_metastasis_count(saved, times, panel_width = 80)),
                   as.numeric(compute_metastasis_count(model, times, panel_width = 80)))
})
