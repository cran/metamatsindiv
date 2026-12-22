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

# Load example data and create model
data(breast_simple)

model <- Model_Gompertz_resection(
  alpha = 0.02,
  mu = 5e-9,
  gamma = 0.67,
  K = 1e12,
  data = breast_simple
)

## ----fig.alt="Cumulative size distribution plot comparing model predictions to observed data"----
plot_cumulative_size_distribution(model, time = 1095, panel_width = 1)

## ----fig.alt="Histogram of metastasis sizes comparing model to observed data"----
plot_meta_distrib(model, time = 1095, panel_width = 1)

## ----fig.alt="Histogram with customized bin sizes"----------------------------
plot_meta_distrib(model, time = 1095, panel_width = 1,
                  breaks = c(0, 5, 10, 15, 20, 30, 50))

## ----fig.alt="Circular visualization of metastasis sizes"---------------------
plot_meta_distrib_circle(model, time = 1095, panel_width = 1)

## ----fig.alt="Line plot showing number of metastases over time"---------------
plot_meta_number(model, panel_width = 1)

## ----fig.alt="Growth curves of the primary tumor and of its metastases over time, with seeding arrows"----
model_nh <- Model_Gompertz_power_law(alpha = 0.03, mu = 1.5e-4, gamma = 0.1)

plot_natural_history(model_nh, t_max = 8 * 365, t_diag = 5 * 365)

## ----fig.alt="Primary tumor under three treatment scenarios, with the metastases of the untreated one"----
scenarios <- list(
  "Uncontrolled growth" = identity,
  "Partial resection" = function(m) with_resection(m, complete = FALSE, remaining_fraction_value = 0.05^(1/3)),
  "Surgical resection" = function(m) with_resection(m)
)

plot_natural_history(model_nh, t_max = 8 * 365, t_diag = 5 * 365, scenarios = scenarios)

## ----fig.alt="One panel per treatment scenario, each with its primary tumor and its metastases", fig.width = 10, fig.height = 4----
plot_natural_history(
  model_nh, t_max = 8 * 365, t_diag = 5 * 365,
  scenarios = scenarios, seeding = names(scenarios)
)

## ----fig.alt="Customized CSD plot with title, subtitle and minimal theme"-----
p <- plot_cumulative_size_distribution(model, time = 1095, panel_width = 1)

# Add title and customize theme
p +
  labs(
    title = "Cumulative Size Distribution at 3 Years",
    subtitle = "Model prediction vs observed data"
  ) +
  theme_minimal()

## ----fig.alt="Histogram with custom colors: steelblue for model, coral for data"----
p <- plot_meta_distrib(model, time = 1095, panel_width = 1)

p +
  scale_fill_manual(values = c("Model" = "steelblue", "Data" = "coral"))

## ----fig.alt="CSD plot with logarithmic x-axis scale for tumor size"----------
p <- plot_cumulative_size_distribution(model, time = 1095, panel_width = 1)

# Log scale for tumor size
p + scale_x_log10()

## ----eval=FALSE---------------------------------------------------------------
# p <- plot_cumulative_size_distribution(model, time = 1095, panel_width = 1)
# 
# ggsave("csd_plot.pdf", p, width = 8, height = 6)
# ggsave("csd_plot.png", p, width = 8, height = 6, dpi = 300)

## -----------------------------------------------------------------------------
# Create two models with different parameters
model1 <- Model_Gompertz_resection(alpha = 0.02, mu = 5e-9, gamma = 0.67, K = 1e12, data = breast_simple)
model2 <- Model_Gompertz_resection(alpha = 0.02, mu = 1e-8, gamma = 0.67, K = 1e12, data = breast_simple)

# Get predictions
pred1 <- meta_distrib(model1, t = 1095, panel_width = 1)
pred2 <- meta_distrib(model2, t = 1095, panel_width = 1)

# Compare number of predicted metastases
cat("Model 1 (mu=5e-9):", length(pred1), "metastases\n")
cat("Model 2 (mu=1e-8):", length(pred2), "metastases\n")

