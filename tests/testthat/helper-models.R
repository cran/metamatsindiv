# Helper functions for creating test model fixtures
# These are automatically loaded before tests run

# Simple Gompertz model (with or without data)
test_model_simple <- function(with_data = TRUE) {
  data <- if (with_data) test_data_indiv_pt() else NULL
  Model_Gompertz(alpha = 0.025, mu = 8e-12, K = 1e12, data = data)
}

# Exponential model (with or without data)
test_model_exponential <- function(with_data = TRUE) {
  data <- if (with_data) test_data_indiv_pt() else NULL
  Model_Exponential(V0 = 1, alpha = 0.01, mu = 1e-11, data = data)
}

# Gompertz model with dormancy (with or without data)
test_model_dormancy <- function(with_data = TRUE) {
  data <- if (with_data) test_data_indiv_pt() else NULL
  Model_Gompertz_dormancy(
    alpha = 0.003,
    mu = 1e-11,
    tau = 100,
    gamma = 0.67,
    K = 1e12,
    data = data
  )
}

# Gompertz model with resection (requires data)
test_model_resection <- function() {
  Model_Gompertz_resection(
    alpha = 0.003,
    mu = 1e-11,
    gamma = 0.67,
    K = 1e12,
    data = test_data_indiv_pt()
  )
}

# Gompertz model with partial resection (requires data)
test_model_partial_resection <- function(remaining_fraction = 0.5) {
  Model_Gompertz_partial_resection(
    alpha = 0.003,
    mu = 1e-11,
    gamma = 0.67,
    remaining_fraction = remaining_fraction,
    K = 1e12,
    data = test_data_indiv_pt()
  )
}

# --- PT Model fixtures ---

test_pt_model_gompertz_alpha_K <- function() {
  PTModel_Gompertz_alpha_K(idx = c(1, 2))
}

# --- Meta Model fixtures ---

test_meta_model_gompertz_alpha_K <- function() {
  MetaModel_Gompertz_alpha_K(idx = c(1, 2))
}

# --- Standard parameter values for testing ---

# Gompertz PT/metastasis growth with power-law dissemination d(V) = mu * V^gamma,
# PT of `size_mm` at diagnosis. Uses the closed-form integrator.
test_model_power_law <- function(alpha = 0.03, mu = 1, gamma = 0.1, K = 1e12,
                                 size_mm = 40) {
  meta <- as.GrowthMeta(Growth_Gompertz_alpha_K(c(1, 2)), indep_growth = TRUE)
  meta$parameters$type[] <- PARAM_TYPE_SHARED
  meta$parameters$status[] <- NA
  ModelObject(
    name = "Gompertz x power-law",
    pt_growth = PTModel_Gompertz_alpha_K(c(1, 2)),
    meta_growth = meta,
    dissemination = DissModel_Gamma(c(3, 4)),
    initial_param = c(alpha, K, mu, gamma),
    data = test_data_indiv_pt(size_mm)
  )
}
