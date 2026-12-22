## ----include = FALSE----------------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>",
  fig.width = 7,
  fig.height = 5
)
ggplot2::theme_set(ggplot2::theme_minimal())

## ----eval=FALSE---------------------------------------------------------------
# # Install from source (development version)
# devtools::install_local("path/to/metamatsindiv")

## ----setup--------------------------------------------------------------------
library(metamatsindiv)

## -----------------------------------------------------------------------------
# Convert diameter (mm) to cells
diam2cell(15)  # 15mm tumor

# Convert cells to diameter (mm)
cell2diam(1e9)  # 1 billion cells

## -----------------------------------------------------------------------------
# Minimal data: primary tumor at diagnosis
data_minimal <- DataIndiv(tumor_data = tibble::tibble(
  tumor_id = 0L,
  time = 0,
  value = diam2cell(25)  # 25mm primary tumor
))

print(data_minimal)

## -----------------------------------------------------------------------------
# Full data: primary tumor + metastases at follow-up
data_full <- DataIndiv(tumor_data = tibble::tibble(
  tumor_id = c(0L, 1L, 2L, 3L),
  time = c(0, 1095, 1095, 1095),  # 3-year follow-up
  value = diam2cell(c(25, 10, 6, 4))  # PT + 3 metastases
))

print(data_full)
summary(data_full)

## -----------------------------------------------------------------------------
# Load built-in dataset
data(breast_simple)
print(breast_simple)

# Convert to tibble for manipulation
tibble::as_tibble(breast_simple)

# View sizes in mm
cell2diam(tibble::as_tibble(breast_simple)$value)

## -----------------------------------------------------------------------------
# Gompertz model with surgical resection
model <- Model_Gompertz_resection(
  alpha = 0.02,     # Growth rate
  mu = 5e-9,        # Dissemination coefficient (matches dataset)
  gamma = 0.67,     # Surface area scaling
  K = 1e12,         # Carrying capacity
  data = breast_simple
)

print(model)

## -----------------------------------------------------------------------------
# Size of metastasis after 500 days of growth
growth(model, x = 500, birth_time = 0, t_diag = -1, type = "meta")

# Multiple time points
growth(model, x = c(100, 200, 500, 1000), birth_time = 0, t_diag = -1, type = "meta")

## -----------------------------------------------------------------------------
# Get predicted metastasis sizes at 3 years (1095 days)
meta_sizes <- meta_distrib(model, t = 1095, panel_width = 1)
head(meta_sizes)

# How many metastases are predicted?
length(meta_sizes)

# Size range in mm
cat("Size range:", round(min(cell2diam(meta_sizes)), 1), "-",
    round(max(cell2diam(meta_sizes)), 1), "mm\n")

## ----fig.alt="Cumulative size distribution comparing model predictions to observed metastasis data"----
# Cumulative size distribution plot
plot_cumulative_size_distribution(model, time = 1095, panel_width = 1)

## ----fig.alt="Histogram showing distribution of metastasis sizes from model and observed data"----
# Metastasis distribution histogram
plot_meta_distrib(model, time = 1095, panel_width = 1)

## ----fig.alt="Complete workflow example showing cumulative size distribution plot"----
library(metamatsindiv)

# 1. Load data (or create your own DataIndiv)
data(breast_simple)

# 2. Create model
model <- Model_Gompertz_resection(
  alpha = 0.02,
  mu = 5e-9,
  gamma = 0.67,
  K = 1e12,
  data = breast_simple
)

# 3. Inspect model
print(model)

# 4. Compute predictions
predicted_sizes <- meta_distrib(model, t = 1095, panel_width = 1)
cat("Predicted number of metastases:", length(predicted_sizes), "\n")
cat("Predicted size range (mm):",
    round(min(cell2diam(predicted_sizes)), 1), "-",
    round(max(cell2diam(predicted_sizes)), 1), "\n")

# 5. Visualize
plot_cumulative_size_distribution(model, time = 1095, panel_width = 1)

