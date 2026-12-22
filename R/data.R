#' Simulated breast cancer data: Simple case
#'
#' A simulated dataset representing a breast cancer patient with hepatic
#' metastases following surgical resection. Contains primary tumor size at
#' diagnosis and metastases observed at 3-year follow-up.
#'
#' @format A [DataIndiv] object containing tumor observations:
#' \describe{
#'   \item{tumor_id}{0 for primary tumor, 1-4 for metastases}
#'   \item{time}{Observation time in days (0 = diagnosis, 1095 = 3 years)}
#'   \item{value}{Tumor size in number of cells}
#' }
#'
#' @details
#' Clinical scenario: Patient diagnosed with 25mm invasive ductal carcinoma,
#' surgically resected at diagnosis. CT scan at 3 years shows 4 liver metastases of 3.6 to 9.1 mm (metastases of at least 3 mm are kept).
#'
#' Generated using Model_Gompertz_resection with parameters:
#' alpha = 0.02, mu = 5e-9, gamma = 0.67, K = 1e12.
#'
#' Sizes include 10% measurement error (lognormal).
#'
#' @seealso [breast_followup], [breast_fitting], [DataIndiv],
#'   [Model_Gompertz_resection()]
#'
#' @examples
#' # Load and view the data
#' data(breast_simple)
#' print(breast_simple)
#'
#' # Convert to tibble
#' tibble::as_tibble(breast_simple)
#'
#' # View sizes in mm
#' cell2diam(tibble::as_tibble(breast_simple)$value)
#'
#' # Use with a model (parameters match dataset generation)
#' model <- Model_Gompertz_resection(
#'   alpha = 0.02,
#'   mu = 5e-9,
#'   gamma = 0.67,
#'   K = 1e12,
#'   data = breast_simple
#' )
#'
"breast_simple"

#' Simulated breast cancer data: Follow-up observations
#'
#' A simulated dataset representing a breast cancer patient with hepatic
#' metastases observed at two timepoints (2 years and 3 years),
#' demonstrating disease progression following surgical resection.
#'
#' @format A [DataIndiv] object containing tumor observations:
#' \describe{
#'   \item{tumor_id}{0 for primary tumor, 1-11 for metastases}
#'   \item{time}{Observation time in days (0, 730, 1095)}
#'   \item{value}{Tumor size in number of cells}
#' }
#'
#' @details
#' Clinical scenario: Patient diagnosed with 25mm invasive ductal carcinoma,
#' surgically resected at diagnosis. Follow-up imaging shows:
#' - 2 years: 3 metastases (2.6 to 4.3 mm)
#' - 3 years: 11 metastases (2.1 to 9.8 mm), showing disease progression
#'
#' Metastases of at least 2 mm are kept.
#'
#' Generated using Model_Gompertz_resection with parameters:
#' alpha = 0.02, mu = 8e-9, gamma = 0.67, K = 1e12.
#'
#' Sizes include 10% measurement error (lognormal).
#'
#' @seealso [breast_simple], [breast_fitting], [DataIndiv],
#'   [Model_Gompertz_resection()]
#'
#' @examples
#' # Load and view the data
#' data(breast_followup)
#' print(breast_followup)
#'
#' # View observations by timepoint
#' library(dplyr)
#' tibble::as_tibble(breast_followup) %>%
#'   group_by(time) %>%
#'   summarise(n_tumors = n(), mean_size_mm = mean(cell2diam(value)))
#'
"breast_followup"

#' Simulated breast cancer data: High metastatic burden
#'
#' A simulated dataset representing a breast cancer patient with high
#' metastatic burden (14 metastases), useful for demonstrating parameter
#' estimation and model fitting.
#'
#' @format A [DataIndiv] object containing tumor observations:
#' \describe{
#'   \item{tumor_id}{0 for primary tumor, 1-14 for metastases}
#'   \item{time}{Observation time in days (0 = diagnosis, 1095 = 3 years)}
#'   \item{value}{Tumor size in number of cells}
#' }
#'
#' @details
#' Clinical scenario: Patient diagnosed with 25mm invasive ductal carcinoma,
#' surgically resected at diagnosis. CT scan at 3 years shows 14 liver metastases of 2.0 to 11.2 mm (metastases of at least 2 mm are kept).
#'
#' Generated using Model_Gompertz_resection with parameters:
#' alpha = 0.02, mu = 1e-8, gamma = 0.67, K = 1e12.
#'
#' This dataset is suitable for:
#' - Demonstrating model fitting with [fit_csd()] or [fit_wasserstein_fixed_t()]
#' - Testing parameter estimation convergence
#' - Visualizing metastasis distributions
#'
#' Sizes include 10% measurement error (lognormal).
#'
#' @seealso [breast_simple], [breast_followup], [DataIndiv],
#'   [fit_csd()], [fit_wasserstein_fixed_t()], [Model_Gompertz_resection()]
#'
#' @examples
#' # Load and view the data
#' data(breast_fitting)
#' print(breast_fitting)
#' summary(breast_fitting)
#'
#' # Create model for fitting (parameters match dataset generation)
#' model <- Model_Gompertz_resection(
#'   alpha = 0.02,
#'   mu = 1e-8,
#'   gamma = 0.67,
#'   K = 1e12,
#'   data = breast_fitting
#' )
#'
#' # Configure for fitting
#' model <- set_param_bounds(model,
#'   pt = list(alpha = c(0.005, 0.05)),
#'   dissemination = list(mu = c(1e-10, 1e-7), gamma = c(0.5, 1.0))
#' )
#'
"breast_fitting"
