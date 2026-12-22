# metamatsindiv 1.0.0

First release on CRAN. The package was named `metamats` before October 2026; models saved under that name still load.

* Individual model of metastasis: growth of the primary tumor and of the metastases, dissemination rate, resection and dormancy, number and size distribution of the metastases over time.
* Predefined models (`Model_Gompertz()`, `Model_Gompertz_resection()`, `Model_Gompertz_partial_resection()`, `Model_Gompertz_dormancy()`, `Model_Exponential()`, `Model_Gompertz_power_law()`) and building blocks for custom growth and dissemination laws, in R or C++.
* C++ backend: Simpson quadrature with Hermite interpolation, and a closed form for the Gompertz model with power-law dissemination.
* Fit of a patient's parameters to the sizes of their metastases: `fit_csd()`, `fit_csd_fixed_t()` and `fit_wasserstein_fixed_t()`.
* Simulation of patients (`simulate()`) and plots of the predictions against the data.
* `natural_history()` and `plot_natural_history()`: size of the primary tumor and of the metastases it seeds from the birth of the primary tumor, under a list of treatment scenarios (e.g. `with_resection()`). The time of diagnosis can be given directly, without data.
