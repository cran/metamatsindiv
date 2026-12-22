# Guards for sizes that are never reached and for an empty PT.

test_that("Gompertz time to growth is +Inf at or above K", {
  K <- 1e12
  alpha <- 0.01
  beta <- alpha / log(K)
  time_f <- Growth_Gompertz_alpha_beta(c(1, 2))$time_f

  for (V in c(K, 2 * K)) {
    expect_equal(.call(time_f, x = V, param = c(alpha, beta), birth_time = 0, t_diag = NA), Inf)
    expect_equal(time_gompertz_alpha_beta(V, alpha, beta), Inf)
  }
  expect_true(is.finite(.call(time_f, x = 0.5 * K, param = c(alpha, beta), birth_time = 0, t_diag = NA)))
})

test_that("resection time functions are +Inf for sizes the PT never reaches", {
  # alpha = 0.01, K = 1e12, t_resection = 100 (clinical); t_diag = 500 so the
  # PT is resected at age 600, when it has V(600) cells.
  param <- c(0.01, 1e12, 100)
  base <- Growth_Gompertz_alpha_K(c(1, 2))
  V_res <- .call(base$growth_f, x = 600, param = c(0.01, 1e12), birth_time = 0, t_diag = NA)

  complete <- with_resection(base, t_resection_idx = 3)
  expect_equal(.call(complete$time_f, x = 2 * V_res, param = param, birth_time = 0, t_diag = 500), Inf)
  expect_equal(.call(complete$time_f, x = V_res / 2, param = param, birth_time = 0, t_diag = 500),
               .call(base$time_f, x = V_res / 2, param = c(0.01, 1e12), birth_time = 0, t_diag = NA),
               tolerance = 1e-10)

  native <- GrowthPT_gompertz_alpha_K_resection(c(1, 2, 3))
  expect_equal(.call(native$time_f, x = 2 * V_res, param = param, birth_time = 0, t_diag = 500), Inf)

  partial <- GrowthPT_gompertz_alpha_K_partial_resection(c(1, 2, 3, 4))
  expect_equal(.call(partial$time_f, x = 2 * V_res, param = c(param, 0.5), birth_time = 0, t_diag = 500), Inf)

  # t_diag < 0 (computing t_diag itself) still bypasses the resection.
  expect_true(is.finite(.call(native$time_f, x = 2 * V_res, param = param, birth_time = 0, t_diag = -1)))
})

test_that("power-law dissemination is 0 for an empty PT, whatever gamma", {
  diss_f <- .get_diss_f(DissModel_Gamma(c(1, 2)))
  for (gamma in c(0, 0.5, 1, -0.5)) {
    expect_equal(.call(diss_f, x = 0, param = c(1e-3, gamma), birth_time = NA, t_diag = NA), 0)
  }
  expect_equal(.call(diss_f, x = 4, param = c(2, 0.5), birth_time = NA, t_diag = NA), 4)
})

# gamma = 0: d(V) = mu for any non-empty PT, so N(T) = mu * T up to the
# resection. The E_1 closed form is 0 * (Inf - Inf) there and needs its own
# branch.
test_that("closed-form N(t), births and threshold times are exact for gamma = 0", {
  mu <- 0.01
  model <- Model_Gompertz_resection(alpha = 0.03, mu = mu, gamma = 0, data = test_data_indiv_pt(40))
  t_diag <- get_t_diag(model)

  N <- as.numeric(compute_metastasis_count(model, c(-500, 0, 365)))
  expect_equal(N, mu * c(t_diag - 500, t_diag, t_diag))

  births <- meta_birth_times(model, t_max = t_diag)
  expect_equal(births, seq_len(floor(mu * t_diag)) / mu)

  backend <- .model_backend(model, panel_width = 80, t_max = t_diag + 1000)
  expect_equal(find_threshold_time(backend, 1), 1 / mu - t_diag)
  expect_equal(find_threshold_time(backend, mu * t_diag + 1), Inf)
})

test_that("gamma = 0 keeps seeding at rate mu after a partial resection", {
  mu <- 0.01
  model <- Model_Gompertz_partial_resection(alpha = 0.03, mu = mu, gamma = 0, remaining_fraction = 0.5,
                                            data = test_data_indiv_pt(40))
  t_diag <- get_t_diag(model)

  expect_equal(as.numeric(compute_metastasis_count(model, c(0, 365))), mu * (t_diag + c(0, 365)))
  births <- meta_birth_times(model, t_max = t_diag + 365)
  expect_equal(births, seq_len(floor(mu * (t_diag + 365))) / mu)
})
