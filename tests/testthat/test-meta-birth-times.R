# Births are the integer crossings of N(t) = integral of d(V_PT(s)) ds.

# Reference birth time of metastasis k (simulation time): solve
# integrate(d(V_PT), 0, t) = k with tight tolerances.
reference_birth_time <- function(model, k, diss, upper) {
  t_diag <- get_t_diag(model)
  d_of_t <- function(s) diss(growth(model, s, birth_time = 0, t_diag = t_diag, type = "PT"))
  N_ref <- function(t) integrate(d_of_t, 0, t, rel.tol = 1e-12, abs.tol = 0, subdivisions = 1000L)$value
  uniroot(function(t) N_ref(t) - k, c(0, upper), tol = 1e-8)$root
}

expect_births_match_reference <- function(model, diss, ks, panel_width = 80) {
  t_diag <- get_t_diag(model)
  births <- meta_birth_times(model, t_max = t_diag, panel_width = panel_width)
  ks <- ks[ks <= length(births)]
  ref <- vapply(ks, reference_birth_time, numeric(1), model = model, diss = diss, upper = t_diag)
  expect_lt(max(abs(births[ks] - ref)), 0.1)
}

test_that("birth times are the exact crossings N(t) = k (closed form)", {
  model <- test_model_power_law(alpha = 0.03, mu = 1, gamma = 0.1, size_mm = 40)
  diss <- function(V) 1 * V^0.1

  expect_births_match_reference(model, diss, ks = c(1, 2, 10, 100, 1000, 11000))
})

test_that("birth times are the exact crossings N(t) = k (Simpson path)", {
  withr::local_envvar(METAMATS_DISABLE_CLOSED_FORM = "1")
  model <- test_model_power_law(alpha = 0.03, mu = 1, gamma = 0.1, size_mm = 40)
  diss <- function(V) 1 * V^0.1

  expect_births_match_reference(model, diss, ks = c(1, 2, 10, 100, 1000, 11000))
})

test_that("birth times are the exact crossings N(t) = k (non-closed-form model)", {
  model <- Model_Exponential(V0 = 1, alpha = 0.01, mu = 1e-8, data = test_data_indiv_pt(15))
  diss <- function(V) 1e-8 * V

  expect_births_match_reference(model, diss, ks = c(1, 10, 100, 1000))
})

test_that("closed form and Simpson give the same birth times", {
  model <- test_model_power_law(alpha = 0.03, mu = 1, gamma = 0.1, size_mm = 40)
  t_diag <- get_t_diag(model)
  closed <- meta_birth_times(model, t_max = t_diag)
  simpson <- withr::with_envvar(
    c(METAMATS_DISABLE_CLOSED_FORM = "1"),
    meta_birth_times(model, t_max = t_diag)
  )

  expect_equal(length(closed), length(simpson))
  expect_lt(max(abs(closed - simpson)), 0.1)
})

test_that("birth times do not depend on the panel width", {
  model <- Model_Exponential(V0 = 1, alpha = 0.01, mu = 1e-8, data = test_data_indiv_pt(15))
  t_diag <- get_t_diag(model)
  b5 <- meta_birth_times(model, t_max = t_diag, panel_width = 5)
  b80 <- meta_birth_times(model, t_max = t_diag, panel_width = 80)

  # The last births can differ by one or two: N(t_diag) is interpolated
  # inside an 80-day panel (~0.1 % error on fast exponential growth).
  expect_equal(length(b5), length(b80), tolerance = 0.005)
  n <- min(length(b5), length(b80))
  expect_lt(max(abs(b5[seq_len(n)] - b80[seq_len(n)])), 0.1)
})

test_that("meta_birth_times returns one birth per expected metastasis", {
  model <- test_model_power_law(alpha = 0.03, mu = 1, gamma = 0.1, size_mm = 40)
  t_diag <- get_t_diag(model)

  births <- meta_birth_times(model, t_max = t_diag, panel_width = 80)
  N_diag <- as.numeric(compute_metastasis_count(model, 0, panel_width = 80))

  expect_gt(N_diag, 11000)
  expect_equal(length(births), floor(N_diag))
  expect_true(all(diff(births) > 0))
  expect_true(all(births > 0 & births <= t_diag))
})

test_that("births before t_max < panel_width are returned", {
  model <- test_model_power_law(alpha = 0.03, mu = 1, gamma = 0.1, size_mm = 40)

  # d(V) >= 1 per day from the first cell: a few births in the first 10 days.
  births <- meta_birth_times(model, t_max = 10, panel_width = 80)

  expect_gt(length(births), 5)
  expect_true(all(births <= 10))
})

test_that("meta_birth_times errors above max_births", {
  model <- test_model_power_law(alpha = 0.03, mu = 1, gamma = 0.1, size_mm = 40)
  t_diag <- get_t_diag(model)

  expect_error(
    meta_birth_times(model, t_max = t_diag, panel_width = 80, max_births = 1000),
    class = "err_too_many_births"
  )
})

test_that("meta_distrib forwards max_births to meta_birth_times", {
  model <- test_model_power_law(alpha = 0.03, mu = 1, gamma = 0.1, size_mm = 40)

  # ~11,600 metastases at diagnosis.
  expect_error(meta_distrib(model, 0, max_births = 1000), class = "err_too_many_births")
  expect_gt(length(meta_distrib(model, 0, max_births = 1e5)), 11000)
})

test_that("the size-distribution fits forward max_births", {
  tumor_data <- tibble::tibble(
    tumor_id = c(0L, 1L, 2L),
    time = c(0, 30, 30),
    value = diam2cell(c(40, 5, 8))
  )
  model <- Model_Gompertz_resection(alpha = 0.03, mu = 1, gamma = 0.1,
                                    data = DataIndiv(tumor_data = tumor_data))
  model <- set_param_bounds(model, pt = list(alpha = c(0.01, 0.1)),
                            dissemination = list(mu = c(1e-3, 10), gamma = c(0.05, 1)))
  opts <- list(algorithm = "NLOPT_LN_SBPLX", maxeval = 1)
  # With one evaluation at the starting point (~11,600 metastases), the fits
  # report the too-many-births penalty instead of aborting.
  penalty_floor <- log(.Machine$double.xmax)

  fits <- suppressWarnings(list(
    fit_csd(model, max_births = 1000, opts = opts),
    fit_csd_fixed_t(model, time = 30, max_births = 1000, opts = opts),
    fit_wasserstein_fixed_t(model, time = 30, min_visible_size = 1, max_births = 1000, opts = opts)
  ))
  for (fitted in fits) expect_gt(fitted$fit_criteria, penalty_floor)
})

test_that("closed-form threshold times do not depend on t_max", {
  # Slow growth, 70 mm PT: the inversion bracket spans ~1e-60..a for a large
  # t_max; Newton must still converge to the first seeding time.
  model <- Model_Gompertz(alpha = 0.004, mu = 1e-5, K = 1e12, data = test_data_indiv_pt(70))
  t_diag <- get_t_diag(model)
  diss <- function(V) 1e-5 * V
  ref <- reference_birth_time(model, 1, diss, upper = t_diag) - t_diag

  for (t_max in c(t_diag + 100, 1e5, 1e6)) {
    backend <- .model_backend(model, panel_width = 80, t_max = t_max)
    expect_equal(find_threshold_time(backend, 1), ref, tolerance = 1e-6)
  }
})
