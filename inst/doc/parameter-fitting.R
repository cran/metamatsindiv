## ----include = FALSE----------------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>"
)
ggplot2::theme_set(ggplot2::theme_minimal())

## ----setup, message=FALSE-----------------------------------------------------
library(metamatsindiv)

# Load fitting dataset (14 metastases at 3 years)
data(breast_fitting)

## -----------------------------------------------------------------------------
model <- Model_Gompertz_resection(
  alpha = 0.02,     # Initial guess for growth rate (true value: 0.02)
  mu = 5e-9,        # Initial guess for dissemination (true value: 1e-8)
  gamma = 0.67,     # Dissemination exponent (true value: 0.67)
  K = 1e12,         # Fixed carrying capacity
  data = breast_fitting
)

print(model)

## -----------------------------------------------------------------------------
model <- set_param_bounds(
  model,
  pt = list(alpha = c(0.005, 0.05)),         # alpha bounds
  dissemination = list(
    mu = c(1e-10, 1e-7),                     # mu bounds
    gamma = c(0.5, 1.0)                      # gamma bounds
  )
)

# View current bounds
get_param_bounds(model)

## -----------------------------------------------------------------------------
# Mark alpha, mu, and gamma for optimization (log scale for better convergence)
model <- set_param_optim(model,
  pt = list(alpha = "optim.log"),
  dissemination = list(mu = "optim.log", gamma = "optim")
)

# View model to see parameter status
print(model)

## ----eval=FALSE---------------------------------------------------------------
# # Basic CSD fitting
# fitted_model <- fit_csd(
#   model,
#   panel_width = 1,          # Simpson panel width (days)
#   opts = list(
#     algorithm = "NLOPT_LN_SBPLX",  # Subplex algorithm
#     maxeval = 100         # Maximum iterations
#   )
# )

## -----------------------------------------------------------------------------
fitted_model <- fit_csd_fixed_t(
  model,
  time = 1095,            # Observation time (3 years)
  panel_width = 1,
  opts = list(
    algorithm = "NLOPT_LN_SBPLX",
    maxeval = 100
  )
)

print(fitted_model)

## -----------------------------------------------------------------------------
fitted_wass <- fit_wasserstein_fixed_t(
  model,
  time = 1095,
  panel_width = 1,
  opts = list(
    algorithm = "NLOPT_LN_SBPLX",
    maxeval = 100
  )
)

print(fitted_wass)

## -----------------------------------------------------------------------------
# Get fitted parameter values
cat("Fitted alpha:", get_param_value(fitted_model, "alpha"), "\n")
cat("Fitted mu:", get_param_value(fitted_model, "mu"), "\n")
cat("Fitted gamma:", get_param_value(fitted_model, "gamma"), "\n")

## ----fig.width=7, fig.height=5, fig.alt="Cumulative size distribution showing fitted model predictions versus observed data"----
# Visualize fit
plot_cumulative_size_distribution(fitted_model, time = 1095, panel_width = 1)

## ----eval=FALSE---------------------------------------------------------------
# opts <- list(
#   algorithm = "NLOPT_LN_SBPLX",
#   maxeval = 500,          # Maximum function evaluations
#   xtol_rel = 1e-6,        # Relative tolerance on parameters
#   ftol_rel = 1e-6         # Relative tolerance on objective
# )

## ----eval=FALSE---------------------------------------------------------------
# # Example: fitting multiple datasets
# patients <- list(patient1_data, patient2_data, patient3_data)
# 
# results <- lapply(patients, function(data) {
#   model <- Model_Gompertz_resection(
#     alpha = 0.02, mu = 5e-9, gamma = 0.67, K = 1e12, data = data
#   )
#   model <- set_param_bounds(model,
#     pt = list(alpha = c(0.005, 0.05)),
#     dissemination = list(mu = c(1e-10, 1e-7), gamma = c(0.5, 1.0)))
#   model <- set_param_optim(model,
#     pt = list(alpha = "optim.log"),
#     dissemination = list(mu = "optim.log", gamma = "optim"))
#   fit_csd_fixed_t(model, time = 1095, panel_width = 1)
# })
# 
# # Extract fitted parameters
# fitted_params <- sapply(results, function(m) {
#   c(alpha = get_param_value(m, "alpha"),
#     mu = get_param_value(m, "mu"),
#     gamma = get_param_value(m, "gamma"))
# })

## ----eval=FALSE---------------------------------------------------------------
# model <- set_param_optim(model, dissemination = list(mu = "optim.log"))

## ----eval=FALSE---------------------------------------------------------------
# # Try multiple starting points
# alphas <- c(0.01, 0.02, 0.03)
# mus <- c(5e-9, 1e-8, 5e-8)
# 
# best_fit <- NULL
# best_obj <- Inf
# 
# for (a in alphas) {
#   for (m in mus) {
#     model <- Model_Gompertz_resection(
#       alpha = a, mu = m, gamma = 0.67, K = 1e12, data = breast_fitting
#     )
#     model <- set_param_bounds(
#       model,
#       pt = list(alpha = c(0.005, 0.05)),         # alpha bounds
#       dissemination = list(
#         mu = c(1e-10, 1e-7),                     # mu bounds
#         gamma = c(0.5, 1.0)                      # gamma bounds
#       )
#     )
#     model <- set_param_optim(model,
#       pt = list(alpha = "optim.log"),
#       dissemination = list(mu = "optim.log", gamma = "optim")
#     )
#     fit <- fit_csd_fixed_t(model, time = 1095, panel_width = 1, opts = list(
#       algorithm = "NLOPT_LN_SBPLX",
#       maxeval = 100
#     ))
#     # Compare objective values and keep best
#   }
# }

## ----eval=FALSE---------------------------------------------------------------
# opts <- list(algorithm = "NLOPT_LN_SBPLX", maxeval = 1000)

