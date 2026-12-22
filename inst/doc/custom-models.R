## ----include = FALSE----------------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>"
)
ggplot2::theme_set(ggplot2::theme_minimal())

## ----setup, message=FALSE-----------------------------------------------------
library(metamatsindiv)

# Create example data
breast_simple <- DataIndiv(tumor_data = tibble::tibble(
  tumor_id = c(0L, 1L, 2L, 3L, 4L, 5L),
  time = c(0, rep(365, 5)),
  value = diam2cell(c(20, 12, 8, 6, 5, 15))
))

## -----------------------------------------------------------------------------
# Primary tumor: Gompertz growth
pt_growth <- PTModel_Gompertz_alpha_K(idx = c(1, 2))

# Metastases: Same growth (shared parameters)
meta_growth <- MetaModel_Gompertz_alpha_K(idx = c(1, 2))

# Dissemination: Power-law
dissemination <- DissModel_Gamma(idx = c(3, 4))

## -----------------------------------------------------------------------------
# Mark parameters as shared with PT
meta_growth$parameters$type <- c("shared", "shared")  # alpha, K shared
meta_growth$parameters$status <- c(NA, NA)  # Will inherit from PT

## -----------------------------------------------------------------------------
# Initial parameter values: alpha, K, mu, gamma
initial_params <- c(0.003, 1e12, 1e-11, 0.67)

model <- ModelObject(
  name = "Custom Gompertz with power-law dissemination",
  pt_growth = pt_growth,
  meta_growth = meta_growth,
  dissemination = dissemination,
  initial_param = initial_params,
  data = breast_simple
)

print(model)

## -----------------------------------------------------------------------------
# Start with a basic model, then add resection
pt_growth <- PTModel_Gompertz_alpha_K(idx = c(1, 2))
meta_growth <- MetaModel_Gompertz_alpha_K(idx = c(1, 2), type = "shared", status = NA)

model_with_resection <- ModelObject(
  name = "Gompertz with resection",
  pt_growth = pt_growth,
  meta_growth = meta_growth,
  dissemination = DissModel_Gamma(idx = c(3, 4)),
  initial_param = c(0.003, 1e12, 1e-11, 0.67),
  data = breast_simple
) %>%
  with_resection(target = "pt", t_resection_value = 0)

print(model_with_resection)
plot_cumulative_size_distribution(model_with_resection, time = 365)

## -----------------------------------------------------------------------------
plot_meta_distrib(model_with_resection, time = 365)

## -----------------------------------------------------------------------------
# Add dormancy with 6-month delay
pt_growth <- PTModel_Gompertz_alpha_K(idx = c(1, 2))
meta_growth <- MetaModel_Gompertz_alpha_K(idx = c(1, 2), type = "shared", status = NA)

model_with_dormancy <- ModelObject(
  name = "Gompertz with dormancy",
  pt_growth = pt_growth,
  meta_growth = meta_growth,
  dissemination = DissModel_Gamma(idx = c(3, 4)),
  initial_param = c(0.003, 1e12, 1e-11, 0.67),
  data = breast_simple
) %>%
  with_dormancy(target = "meta", tau_value = 180)

print(model_with_dormancy)
plot_cumulative_size_distribution(model_with_dormancy, time = 365)

## -----------------------------------------------------------------------------
# PT resected at diagnosis, metastases have dormancy
pt_growth <- PTModel_Gompertz_alpha_K(idx = c(1, 2))
meta_growth <- MetaModel_Gompertz_alpha_K(idx = c(1, 2), type = "shared", status = NA)

model_combined <- ModelObject(
  name = "Gompertz with resection and dormancy",
  pt_growth = pt_growth,
  meta_growth = meta_growth,
  dissemination = DissModel_Gamma(idx = c(3, 4)),
  initial_param = c(0.003, 1e12, 1e-11, 0.67),
  data = breast_simple
) %>%
  with_resection(target = "pt", t_resection_value = 0) %>%
  with_dormancy(target = "meta", tau_value = 180)

print(model_combined)
plot_cumulative_size_distribution(model_combined, time = 365)

## -----------------------------------------------------------------------------
# Different dormancy periods for PT and metastases
pt_growth <- PTModel_Gompertz_alpha_K(idx = c(1, 2))
meta_growth <- MetaModel_Gompertz_alpha_K(idx = c(1, 2), type = "shared", status = NA)

model_diff_dormancy <- ModelObject(
  name = "Different dormancy for PT and meta",
  pt_growth = pt_growth,
  meta_growth = meta_growth,
  dissemination = DissModel_Gamma(idx = c(3, 4)),
  initial_param = c(0.003, 1e12, 1e-11, 0.67),
  data = breast_simple
) %>%
  with_dormancy(target = "both", tau_value = c(pt = 90, meta = 180))

print(model_diff_dormancy)
plot_cumulative_size_distribution(model_diff_dormancy, time = 365)

## -----------------------------------------------------------------------------
# Shared tau parameter (same dormancy duration)
pt_growth <- PTModel_Gompertz_alpha_K(idx = c(1, 2))
meta_growth <- MetaModel_Gompertz_alpha_K(idx = c(1, 2), type = "shared", status = NA)

model_shared <- ModelObject(
  name = "Shared dormancy parameter",
  pt_growth = pt_growth,
  meta_growth = meta_growth,
  dissemination = DissModel_Gamma(idx = c(3, 4)),
  initial_param = c(0.003, 1e12, 1e-11, 0.67),
  data = breast_simple
) %>%
  with_dormancy(target = "both", tau_value = 150, shared_tau = TRUE)

print(model_shared)
plot_cumulative_size_distribution(model_shared, time = 365)

## -----------------------------------------------------------------------------
# Primary tumor: Gompertz
pt_model <- PTModel_Gompertz_alpha_K(idx = c(1, 2))

# Metastases: Exponential (different growth law)
meta_model <- MetaModel_Exponential(idx = c(3, 4))

# Dissemination: Proportional
diss_model <- DissModel_Simple(idx = 5)

# Parameters: alpha_pt, K, V0_meta, alpha_meta, mu
params <- c(0.003, 1e12, 0.2, 0.005, 1e-11)

custom_model <- ModelObject(
  name = "Gompertz PT + Exponential Meta",
  pt_growth = pt_model,
  meta_growth = meta_model,
  dissemination = diss_model,
  initial_param = params,
  data = breast_simple
)

print(custom_model)

## ----eval=FALSE---------------------------------------------------------------
# # PT growth uses parameters 1 (alpha) and 2 (K)
# pt <- PTModel_Gompertz_alpha_K(idx = c(1, 2))
# 
# # Dissemination uses parameters 3 (mu) and 4 (gamma)
# diss <- DissModel_Gamma(idx = c(3, 4))

## -----------------------------------------------------------------------------
# PT growth owns alpha (idx 1) and K (idx 2)
pt <- PTModel_Gompertz_alpha_K(idx = c(1, 2))

# Meta growth shares alpha and K with PT
meta <- MetaModel_Gompertz_alpha_K(idx = c(1, 2))
meta$parameters$type <- c("shared", "shared")
meta$parameters$status <- c(NA, NA)

## -----------------------------------------------------------------------------
# Set bounds
model <- set_param_bounds(model,
  pt = list(alpha = c(0.001, 0.01)),
  dissemination = list(mu = c(1e-13, 1e-8), gamma = c(0.1, 1.0))
)

# Mark parameters for optimization
model <- set_param_optim(model,
  pt = list(alpha = "optim.log"),
  dissemination = list(mu = "optim.log", gamma = "optim")
)

print(model)

## -----------------------------------------------------------------------------
# Quick sanity check
preds <- meta_distrib(model, t = 365, panel_width = 1)
cat("Predicted metastases:", length(preds), "\n")
cat("Size range (mm):", round(range(cell2diam(preds)), 1), "\n")

## ----eval=FALSE---------------------------------------------------------------
# # Example documentation
# # Model: Gompertz PT + dormant metastases + power-law dissemination
# # Parameters:
# #   1. alpha: growth rate (/day)
# #   2. K: carrying capacity (cells)
# #   3. tau: dormancy duration (days)
# #   4. mu: dissemination coefficient
# #   5. gamma: dissemination exponent

