## ----include = FALSE----------------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>",
  fig.width = 7,
  fig.height = 5
)
ggplot2::theme_set(ggplot2::theme_minimal())

## ----setup, message=FALSE-----------------------------------------------------
library(metamatsindiv)
library(ggplot2)

# Load example dataset (25mm PT, 3-year follow-up with metastases)
data(breast_simple)

# Create PT-only dataset for non-resection model demos (cleaner plots)
data_pt_only <- DataIndiv(tumor_data = tibble::tibble(
  tumor_id = 0L,
  time = 0,
  value = diam2cell(25)  # 25mm primary tumor at diagnosis
))

## ----model-resection----------------------------------------------------------
model_resection <- Model_Gompertz_resection(
  alpha = 0.02,     # Growth rate
  mu = 5e-9,        # Dissemination coefficient (matches dataset)
  gamma = 0.67,     # Surface area scaling
  K = 1e12,         # Carrying capacity
  data = breast_simple
)

print(model_resection)

## ----plot-resection, fig.cap="Model_Gompertz_resection: Growth trajectories at 3 years post-surgery", fig.alt="Plot showing tumor growth trajectories for Gompertz resection model with primary tumor removed at diagnosis"----
plot(model_resection)

## ----model-gompertz-----------------------------------------------------------
# Use PT-only data for cleaner visualization (no observed metastases to overlay)
model_gompertz <- Model_Gompertz(
  alpha = 0.05,     # Growth rate
  mu = 1e-10,       # Dissemination parameter
  K = 1e12,         # Carrying capacity (fixed)
  data = data_pt_only
)

print(model_gompertz)

## ----plot-gompertz, fig.cap="Model_Gompertz: Growth trajectories over 100 days", fig.alt="Plot showing Gompertz tumor growth trajectories with primary tumor continuing to seed metastases"----
# Shorter follow-up for non-resection models (PT continues seeding)
plot(model_gompertz, t_max_plot = 100)

## ----model-exponential--------------------------------------------------------
# Use PT-only data for cleaner visualization (no observed metastases to overlay)
model_exp <- Model_Exponential(
  V0 = 1,           # Initial tumor size (1 cell)
  alpha = 0.01,     # Growth rate
  mu = 1e-10,       # Dissemination parameter
  data = data_pt_only
)

print(model_exp)

## ----plot-exponential, fig.cap="Model_Exponential: Growth trajectories over 100 days", fig.alt="Plot showing exponential tumor growth trajectories over 100 days"----
# Shorter follow-up for non-resection models (PT continues seeding)
plot(model_exp, t_max_plot = 100)

## ----model-dormancy-----------------------------------------------------------
model_dormancy <- Model_Gompertz_dormancy(
  alpha = 0.02,     # Growth rate
  mu = 5e-9,        # Dissemination coefficient (matches resection model)
  tau = 180,        # Dormancy duration (6 months)
  gamma = 0.67,     # Dissemination exponent (2/3 = surface scaling)
  K = 1e12,         # Carrying capacity (fixed)
  data = breast_simple
)

print(model_dormancy)

## ----plot-dormancy, fig.cap="Model_Gompertz_dormancy: Growth trajectories at 3 years", fig.alt="Plot showing Gompertz tumor growth with dormancy period for metastases"----
plot(model_dormancy)

## ----model-partial------------------------------------------------------------
model_partial <- Model_Gompertz_partial_resection(
  alpha = 0.02,
  mu = 5e-9,
  gamma = 0.67,
  remaining_fraction = 0.3,  # 30% of tumor diameter remaining
  K = 1e12,
  data = breast_simple
)

print(model_partial)

## ----plot-partial, fig.cap="Model_Gompertz_partial_resection: Growth trajectories with 30% tumor remaining", fig.alt="Plot showing tumor growth after partial surgical resection with 30% remaining"----
plot(model_partial)

## ----compare-models, fig.width=9, fig.height=7, fig.alt="Table comparing metastasis predictions across resection models"----
# Create resection models with comparable parameters
models <- list(
  "Resection" = Model_Gompertz_resection(alpha = 0.02, mu = 5e-9, gamma = 0.67, K = 1e12, data = breast_simple),
  "Dormancy (tau=180d)" = Model_Gompertz_dormancy(alpha = 0.02, mu = 5e-9, tau = 180, gamma = 0.67, K = 1e12, data = breast_simple),
  "Partial Resection (30%)" = Model_Gompertz_partial_resection(alpha = 0.02, mu = 5e-9, gamma = 0.67, remaining_fraction = 0.3, K = 1e12, data = breast_simple)
)

# Get predictions at 3 years
results <- lapply(names(models), function(name) {
  metas <- meta_distrib(models[[name]], t = 1095, panel_width = 1)
  if (length(metas) > 0) {
    data.frame(
      Model = name,
      n_metas = length(metas),
      min_size = min(cell2diam(metas)),
      max_size = max(cell2diam(metas)),
      median_size = median(cell2diam(metas))
    )
  } else {
    data.frame(
      Model = name,
      n_metas = 0,
      min_size = NA,
      max_size = NA,
      median_size = NA
    )
  }
})

comparison <- do.call(rbind, results)
knitr::kable(comparison, digits = 1,
  caption = "Model comparison at 3 years post-diagnosis",
  col.names = c("Model", "N Metas", "Min (mm)", "Max (mm)", "Median (mm)")
)

## -----------------------------------------------------------------------------
# Convert doubling time to alpha (approximate)
doubling_time_days <- 100
alpha_estimate <- log(2) / doubling_time_days
cat("For doubling time of", doubling_time_days, "days, alpha ≈", round(alpha_estimate, 4), "/day\n")

## -----------------------------------------------------------------------------
# 10^12 cells corresponds to approximately:
cat("K = 1e12 cells ≈", round(cell2diam(1e12), 0), "mm diameter\n")

