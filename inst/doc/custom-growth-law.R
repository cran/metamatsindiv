## ----include = FALSE----------------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>"
)
ggplot2::theme_set(ggplot2::theme_minimal())

## ----setup, message=FALSE-----------------------------------------------------
library(metamatsindiv)

# Fitting dataset (14 metastases at 3 years)
data(breast_fitting)

## -----------------------------------------------------------------------------
growth_power <- function(x, param, birth_time = NA, t_diag = NA) {
  a <- param[1]
  beta <- param[2]
  (1 + a * (1 - beta) * x)^(1 / (1 - beta))
}

time_power <- function(x, param, birth_time = NA, t_diag = NA) {
  a <- param[1]
  beta <- param[2]
  (x^(1 - beta) - 1) / (a * (1 - beta))
}

## -----------------------------------------------------------------------------
param <- c(a = 0.05, beta = 0.9)
ages <- c(0, 100, 1000, 3000)

growth_power(ages, param)                          # starts at 1 cell, increasing
time_power(growth_power(ages, param), param)       # gives back the ages

## -----------------------------------------------------------------------------
Growth_Power <- function(idx) {
  GrowthSubModel(
    name = "Power growth",
    parameters = ParameterObject(
      names = c("a", "beta"),
      idx = idx,
      type = c(PARAM_TYPE_OWNED, PARAM_TYPE_OWNED),
      status = c(PARAM_STATUS_OPTIM_LOG, PARAM_STATUS_FIXED)
    ),
    growth_f = ModelFunction(
      name = "Power growth",
      parameters_number = 2L,
      result_dim = 1L,
      extra_args = FALSE,
      f = FunctionImpl(symbol = "growth_power", package = "", type = "R")
    ),
    time_f = ModelFunction(
      name = "Power time to growth",
      parameters_number = 2L,
      result_dim = 1L,
      extra_args = FALSE,
      f = FunctionImpl(symbol = "time_power", package = "", type = "R")
    )
  )
}

## -----------------------------------------------------------------------------
pt_growth <- Growth_Power(idx = c(1, 2))

meta_growth <- Growth_Power(idx = c(1, 2))
meta_growth$parameters$type[] <- PARAM_TYPE_SHARED
meta_growth$parameters$status[] <- NA

# Parameters: a, beta, mu, gamma
model <- ModelObject(
  name = "Power growth model",
  pt_growth = as.GrowthPT(pt_growth),
  meta_growth = as.GrowthMeta(meta_growth),
  dissemination = DissModel_Gamma(idx = c(3, 4)),
  initial_param = c(0.05, 0.9, 1e-8, 2/3),
  data = breast_fitting
)
model <- set_param_optim(model, dissemination = list(gamma = "fixed"))
model <- with_resection(model, target = "pt", t_resection_value = 0)

print(model)

## -----------------------------------------------------------------------------
sizes <- meta_distrib(model, t = 1095, panel_width = 5)
length(sizes)                            # number of metastases
summary(cell2diam(sizes))                # diameters (mm)

## ----error = TRUE-------------------------------------------------------------
try({
fit_csd_fixed_t(model, time = 1095, panel_width = 5)
})

## -----------------------------------------------------------------------------
model <- set_param_optim(model, pt = list(beta = "optim"))
model <- set_param_bounds(
  model,
  pt = list(a = c(0.01, 100), beta = c(0.5, 0.95)),
  dissemination = list(mu = c(1e-12, 1e-6))
)

get_param_bounds(model)

## -----------------------------------------------------------------------------
fitted <- fit_csd_fixed_t(model, time = 1095, panel_width = 5)

print(fitted)
fitted$fit_info$converged

## ----fig.width = 7, fig.height = 4--------------------------------------------
plot_meta_distrib(fitted, time = 1095, panel_width = 5)

## -----------------------------------------------------------------------------
gompertz <- Model_Gompertz_resection(alpha = 0.02, mu = 5e-9, gamma = 2/3, K = 1e12, data = breast_fitting)
gompertz <- set_param_optim(gompertz, pt = list(alpha = "optim.log"), dissemination = list(mu = "optim.log", gamma = "fixed"))
gompertz <- set_param_bounds(gompertz, pt = list(alpha = c(0.001, 0.1)), dissemination = list(mu = c(1e-12, 1e-6)))
gompertz <- fit_csd_fixed_t(gompertz, time = 1095, panel_width = 5)

c(power = fitted$fit_criteria, gompertz = gompertz$fit_criteria)

## ----eval = FALSE-------------------------------------------------------------
# fitted <- fit_csd_fixed_t(model, time = 1095, panel_width = 5, opts = list(n_starts = 10, seed = 1))
# fitted$fit_info$starts       # starting point, solution and criterion of every run

## -----------------------------------------------------------------------------
model_dormancy <- with_dormancy(model, target = "meta", tau_value = 100)
print(model_dormancy)

## ----eval = FALSE-------------------------------------------------------------
# .onLoad <- function(libname, pkgname) {
#   register_my_functions()
# }

## ----eval = FALSE-------------------------------------------------------------
# FunctionImpl(symbol = "growth_power", package = "mypackage", type = "C")

