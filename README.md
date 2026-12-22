
<!-- README.md is generated from README.Rmd. Please edit that file -->

# metamatsindiv

**Mathematical Modeling of Metastatic Cancer Progression**

An R package for building and fitting mathematical models of metastatic
disease based on the Iwata et al. (2000) framework. It uses
size-structured partial differential equations (PDEs) to describe how
tumors grow and disseminate metastases over time.

## Installation

The package contains C++ code, so installing it from source needs a C++17 compiler: the Xcode Command Line Tools on macOS (`xcode-select --install`), Rtools on Windows, or `g++` / `clang` on Linux.

``` r
# Install from source, with the vignettes
devtools::install("path/to/metamatsindiv", build_vignettes = TRUE)

# Or load for development
devtools::load_all()
```

## Quick Start

``` r
library(metamatsindiv)

# Load example breast cancer dataset
data(breast_simple)

# Create a Gompertz resection model (PT removed at diagnosis)
model <- Model_Gompertz_resection(
  alpha = 0.02,     # Growth rate (/day)
  mu = 5e-9,        # Dissemination rate
  gamma = 0.67,     # Surface area scaling
  K = 1e12,         # Carrying capacity (cells)
  data = breast_simple
)

# Visualize predictions vs observed data at 3 years
plot_cumulative_size_distribution(model, time = 1095, panel_width = 1)
```

<img src="man/figures/README-quick-start-1.png" alt="Cumulative size distribution plot showing model predictions vs observed metastasis data at 3 years" width="70%" />

## Core Concepts

### The Metastatic Process

The package models three components of metastatic disease:

| Component | Description | Examples |
|----|----|----|
| **Primary Tumor Growth** | How the main tumor grows over time | Gompertz, Exponential, Logistic |
| **Metastasis Growth** | How secondary tumors grow after seeding | Gompertz, Exponential, with dormancy |
| **Dissemination** | Rate at which new metastases are produced | Proportional, Power-law, Constant |

### Key Parameters

| Parameter | Description            | Typical Range     |
|-----------|------------------------|-------------------|
| `alpha`   | Growth rate            | 0.005 - 0.05 /day |
| `K`       | Carrying capacity      | ~10^12 cells      |
| `mu`      | Dissemination rate     | 10^-9 - 10^-6     |
| `gamma`   | Dissemination exponent | 0.5 - 1.0         |
| `tau`     | Dormancy duration      | 0 - 365 days      |

## Pre-built Models

``` r
# Signatures of the constructors (replace the arguments by values to run them)

# Simple Gompertz model (recommended starting point)
Model_Gompertz(alpha, mu, K, data)

# Exponential growth
Model_Exponential(V0, alpha, mu, data)

# Gompertz with dormancy period and power-law dissemination
Model_Gompertz_dormancy(alpha, mu, tau, gamma, K, data)

# Post-surgical models
Model_Gompertz_resection(alpha, mu, gamma, K, data)
Model_Gompertz_partial_resection(alpha, mu, gamma, remaining_fraction, K, data)
```

## Adding Features with Wrappers

Use pipe-friendly wrappers to add resection and dormancy to any model:

``` r
data <- breast_simple

# Start with a basic model and add features
model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12, data = data) %>%
  with_resection(target = "pt", t_resection_value = 0) %>%
  with_dormancy(target = "meta", tau_value = 150)

# Apply to both primary tumor and metastases
model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12, data = data) %>%
  with_dormancy(target = "both", tau_value = c(pt = 90, meta = 180))

# Use shared parameters
model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12, data = data) %>%
  with_dormancy(target = "both", tau_value = 100, shared_tau = TRUE)
```

**Wrapper advantages:** - Composable with pipe operator (`%>%`) -
Automatic parameter index management - Apply to PT, meta, or both
independently - Works with any model (pre-built or custom)

## Parameter Estimation

Fit model parameters to clinical data:

``` r
# Set parameter bounds
model <- set_param_bounds(model,
  pt = list(alpha = c(0.005, 0.05)),
  dissemination = list(mu = c(1e-10, 1e-7), gamma = c(0.5, 1.0))
)

# Mark parameters for optimization (log scale for rates)
model <- set_param_optim(model,
  pt = list(alpha = "optim.log"),
  dissemination = list(mu = "optim.log", gamma = "optim")
)

# Fit using cumulative size distribution
fitted <- fit_csd_fixed_t(model, time = 1095, panel_width = 1,
  opts = list(algorithm = "NLOPT_LN_SBPLX", maxeval = 500)
)

# Or fit using Wasserstein distance
fitted <- fit_wasserstein_fixed_t(model, time = 1095, panel_width = 1)
```

## Data Format

Patient data uses `DataIndiv` objects with three columns:

| Column     | Type    | Description                            |
|------------|---------|----------------------------------------|
| `tumor_id` | integer | 0 = primary tumor, \>0 = metastasis ID |
| `time`     | numeric | Days from diagnosis                    |
| `value`    | numeric | Tumor size in cells                    |

### Unit Conversions

``` r
diam2cell(15)   # 15mm diameter -> cells
cell2diam(1e9)  # 1 billion cells -> mm diameter
```

## Visualization

``` r
# Cumulative size distribution (model vs data)
plot_cumulative_size_distribution(model, time = 1095, panel_width = 1)
```

<img src="man/figures/README-csd-plot-1.png" alt="Cumulative size distribution comparing model predictions to observed metastasis data" width="70%" />

``` r
# Metastasis size histogram
plot_meta_distrib(model, time = 1095, panel_width = 1)
```

<img src="man/figures/README-histogram-plot-1.png" alt="Histogram showing distribution of metastasis sizes from model and observed data" width="70%" />

``` r
# Other visualization options
plot_meta_distrib_circle(model, time = 1095, panel_width = 1)  # Circular visualization
plot_meta_number(model, panel_width = 1)                        # Metastasis count over time
```

## Simulation

Generate synthetic patient data:

``` r
simulated <- simulate(model, t = 365, n_meta = 5, error_sd = 0.1, seed = 123)
tibble::as_tibble(simulated)
```

## Documentation

``` r
vignette("getting-started", package = "metamatsindiv")
vignette("predefined-models", package = "metamatsindiv")
vignette("parameter-fitting", package = "metamatsindiv")
vignette("visualization", package = "metamatsindiv")
vignette("custom-models", package = "metamatsindiv")
```

## Example Datasets

``` r
data(breast_simple)     # Single observation time
data(breast_followup)   # Multiple observation times
data(breast_fitting)    # Larger dataset for fitting
```

## References

Iwata, K., Kawasaki, K., & Shigesada, N. (2000). A dynamical model for
the growth and size distribution of multiple metastatic tumors. *Journal
of Theoretical Biology*, 203(2), 177-186.

Benzekry, S., Tracz, A., Mastri, M., Corbelli, R., Barbolosi, D., &
Ebos, J.M. (2016). Modeling Spontaneous Metastasis following Surgery: An
In Vivo-In Silico Approach. *Cancer Research*, 76(3), 535-547. doi:
10.1158/0008-5472.CAN-15-1389

Bilous, M. et al. (2019). Quantitative mathematical modeling of clinical
brain metastasis dynamics in non-small cell lung cancer. *Scientific
Reports*, 9, 13018.

Bigarre, C., Bertucci, F. et al. (2023). Mechanistic modeling of
metastatic relapse in early breast cancer to investigate the biological
impact of prognostic biomarkers. *Computer Methods and Programs in
Biomedicine*.

## Authors

Célestin Bigarre (<celestin.bigarre@inria.fr>)
Linh Nguyen Phuong (<linh.nguyen-phuong@inria.fr>)
Romain Zakrajsek (<romain.zakrajsek@inria.fr>)
Sébastien Benzekry (<sebastien.benzekry@inria.fr>)

## License

[GPL-3](https://www.gnu.org/licenses/gpl-3.0.html)
