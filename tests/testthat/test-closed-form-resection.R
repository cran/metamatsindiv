# Closed-form N(t) for Gompertz x power-law with partial PT resection.
# After resection at T_res the PT keeps a constant volume V_res, so
#   N(T) = N(T_res) + mu * V_res^gamma * (T - T_res).

partial_resection_model <- function(remaining_fraction = 0.5, t_resection = 60) {
  model <- Model_Gompertz_partial_resection(
    alpha = 0.01, mu = 1e-3, gamma = 0.5, remaining_fraction = remaining_fraction,
    K = 1e12, data = test_data_indiv_pt(30)
  )
  set_param(model, pt = c(t_resection = t_resection))
}

# Reference N at clinical time t, from quadrature of mu * V(s)^gamma.
reference_N <- function(model, t, mu = 1e-3, gamma = 0.5) {
  t_diag <- get_t_diag(model)
  d_of_s <- function(s) {
    V <- growth(model, s, birth_time = 0, t_diag = t_diag, type = "PT")
    ifelse(V > 0, mu * V^gamma, 0)
  }
  T_res <- t_diag + get_param_growth_pt(model)[["t_resection"]]
  T_end <- t_diag + t
  N_before <- integrate(d_of_s, 0, min(T_end, T_res), rel.tol = 1e-12, abs.tol = 0, subdivisions = 1000L)$value
  N_before + if (T_end > T_res) d_of_s(T_res + 1) * (T_end - T_res) else 0
}

test_that("partial resection N(t) is exact (closed form)", {
  model <- partial_resection_model()
  times <- c(-100, 0, 30, 60, 61, 200, 1000)

  N <- as.numeric(compute_metastasis_count(model, times, panel_width = 80))
  ref <- vapply(times, reference_N, numeric(1), model = model)

  expect_equal(N, ref, tolerance = 1e-8)
})

test_that("closed form and Simpson agree for partial resection", {
  model <- partial_resection_model()
  times <- c(0, 200, 1000)

  closed <- as.numeric(compute_metastasis_count(model, times, panel_width = 80))
  simpson <- withr::with_envvar(
    c(METAMATS_DISABLE_CLOSED_FORM = "1"),
    as.numeric(compute_metastasis_count(model, times, panel_width = 1))
  )

  expect_equal(closed, simpson, tolerance = 1e-4)
})

test_that("threshold times after a partial resection are exact", {
  model <- partial_resection_model()
  t_diag <- get_t_diag(model)
  backend <- .model_backend(model, panel_width = 80, t_max = t_diag + 2000)

  N_res <- reference_N(model, 60)
  rate_after <- reference_N(model, 1060) - reference_N(model, 60)
  rate_after <- rate_after / 1000

  k <- ceiling(N_res) + 10
  expect_equal(find_threshold_time(backend, k), 60 + (k - N_res) / rate_after, tolerance = 1e-8)
  # Before the resection the Gompertz inversion still applies.
  k0 <- floor(N_res / 2)
  t0 <- find_threshold_time(backend, k0)
  expect_equal(reference_N(model, t0), k0, tolerance = 1e-8)
})

test_that("birth times continue linearly after a partial resection", {
  model <- partial_resection_model()
  t_diag <- get_t_diag(model)

  births <- meta_birth_times(model, t_max = t_diag + 500)
  N_end <- reference_N(model, 500)
  expect_equal(length(births), floor(N_end))

  N_res <- reference_N(model, 60)
  rate_after <- (N_end - N_res) / 440
  k <- round(seq(ceiling(N_res), floor(N_end), length.out = 5))
  expect_equal(births[k] - t_diag, 60 + (k - N_res) / rate_after, tolerance = 1e-8)
})

test_that("complete resection (remaining_fraction = 0) stops dissemination", {
  model <- partial_resection_model(remaining_fraction = 0)
  N <- as.numeric(compute_metastasis_count(model, c(60, 500), panel_width = 80))

  expect_equal(N[2], N[1])
  expect_equal(N[1], reference_N(model, 60), tolerance = 1e-8)
})
