# Model_Gompertz_power_law(): Gompertz x power-law with optional PT resection
# and metastasis pause after diagnosis.

N_at <- function(model, times = c(-100, 0, 60, 500)) {
  as.numeric(compute_metastasis_count(model, times, panel_width = 80))
}

test_that("without resection the PT keeps seeding", {
  model <- Model_Gompertz_power_law(alpha = 0.01, mu = 1e-3, gamma = 0.5)

  expect_s3_class(model, "ModelObject")
  expect_equal(model$parameters_value, c(0.01, 1e12, 1e-3, 0.5))
  expect_equal(get_pt_model(model)$name, PTModel_Gompertz_alpha_K(c(1, 2))$name)
  expect_equal(get_diss_model(model)$name, DissModel_Gamma(c(1, 2))$name)
  expect_equal(model$name, "Gompertz model with power-law dissemination")
})

test_that("complete resection matches Model_Gompertz_resection()", {
  data <- test_data_indiv_pt(30)
  model <- Model_Gompertz_power_law(alpha = 0.01, mu = 1e-3, gamma = 0.5, t_resection = 0, data = data)
  reference <- Model_Gompertz_resection(alpha = 0.01, mu = 1e-3, gamma = 0.5, data = data)

  expect_equal(model$parameters_value, c(0.01, 1e12, 0, 1e-3, 0.5))
  expect_equal(class(model), class(reference))
  expect_equal(get_param_growth_pt(model), get_param_growth_pt(reference))
  expect_equal(N_at(model), N_at(reference))
})

test_that("partial resection matches Model_Gompertz_partial_resection()", {
  data <- test_data_indiv_pt(30)
  model <- Model_Gompertz_power_law(alpha = 0.01, mu = 1e-3, gamma = 0.5, t_resection = 60,
                                    remaining_fraction = 0.5, data = data)
  reference <- Model_Gompertz_partial_resection(alpha = 0.01, mu = 1e-3, gamma = 0.5,
                                                remaining_fraction = 0.5, data = data)
  reference <- set_param(reference, pt = c(t_resection = 60))

  expect_equal(model$parameters_value, c(0.01, 1e12, 60, 0.5, 1e-3, 0.5))
  expect_s3_class(model, "Model_gompertz_alpha_K_partial_resection")
  expect_equal(get_param_growth_pt(model), get_param_growth_pt(reference))
  expect_equal(N_at(model), N_at(reference))
})

test_that("a remaining fraction of 0 keeps the partial-resection structure", {
  model <- Model_Gompertz_power_law(alpha = 0.01, mu = 1e-3, gamma = 0.5, t_resection = 0, remaining_fraction = 0)
  expect_equal(names(get_param_growth_pt(model)), c("alpha", "K", "t_resection", "remaining_fraction"))
  expect_s3_class(model, "Model_gompertz_alpha_K_partial_resection")

  complete <- Model_Gompertz_power_law(alpha = 0.01, mu = 1e-3, gamma = 0.5, t_resection = 0)
  expect_equal(names(get_param_growth_pt(complete)), c("alpha", "K", "t_resection"))
  expect_false(inherits(complete, "Model_gompertz_alpha_K_partial_resection"))
})

test_that("a later resection seeds more metastases", {
  data <- test_data_indiv_pt(30)
  at_diag <- Model_Gompertz_power_law(alpha = 0.01, mu = 1e-3, gamma = 0.5, t_resection = 0, data = data)
  later <- Model_Gompertz_power_law(alpha = 0.01, mu = 1e-3, gamma = 0.5, t_resection = 130, data = data)

  N0 <- N_at(at_diag, c(0, 500))
  N130 <- N_at(later, c(0, 500))
  expect_equal(N0[1], N130[1])
  expect_equal(N0[2], N0[1])
  expect_gt(N130[2], N0[2])
})

test_that("the metastases share alpha and K and can be paused", {
  model <- Model_Gompertz_power_law(alpha = 0.01, mu = 1e-3, gamma = 0.5, t_resection = 0, meta_pause = c(0, 130))

  expect_equal(model$parameters_value, c(0.01, 1e12, 0, 1e-3, 0.5, 0, 130))
  expect_equal(get_param_dissemination(model), c(mu = 1e-3, gamma = 0.5))
  expect_equal(get_param_growth_meta(model), c(alpha = 0.01, K = 1e12, pause_start = 0, pause_end = 130))
  expect_s3_class(get_meta_model(model), "GrowthMeta")
  expect_match(model$name, "metastasis pause")
})

test_that("invalid treatment options are rejected", {
  expect_error(Model_Gompertz_power_law(0.01, 1e-3, 0.5, t_resection = -1))
  expect_error(Model_Gompertz_power_law(0.01, 1e-3, 0.5, t_resection = 0, remaining_fraction = 1.5))
  expect_error(Model_Gompertz_power_law(0.01, 1e-3, 0.5, t_resection = 0, remaining_fraction = -0.1))
  expect_error(Model_Gompertz_power_law(0.01, 1e-3, 0.5, remaining_fraction = 0.5), "needs")
  expect_error(Model_Gompertz_power_law(0.01, 1e-3, 0.5, meta_pause = c(130, 0)))
  expect_error(Model_Gompertz_power_law(0.01, 1e-3, 0.5, meta_pause = 130))
})
