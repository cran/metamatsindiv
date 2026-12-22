#' Plot model distribution of metastases vs observed distribution
#'
#' @param self [any] Model object
#' @param ... Extra arguments for methods
#'
#' @return A ggplot object
#'
#' @examples
#' model <- Model_Gompertz_resection(
#'   alpha = 0.02, mu = 5e-9, gamma = 0.67, K = 1e12,
#'   data = breast_simple
#' )
#' # Histogram of the predicted and observed metastasis diameters, 3 years after diagnosis
#' plot_meta_distrib(model, time = 1095)
#'
#' @export
plot_meta_distrib <- function(self, ...) {
  UseMethod("plot_meta_distrib", self)
}


#' Plot number of metastasis in time
#'
#' @param self [any] Model object
#' @param ... Extra arguments for methods
#'
#' @return A ggplot object
#'
#' @examples
#' model <- Model_Gompertz_resection(
#'   alpha = 0.02, mu = 5e-9, gamma = 0.67, K = 1e12,
#'   data = breast_simple
#' )
#' # Number of metastases larger than 5 mm over time
#' plot_meta_number(model)
#'
#' @export
plot_meta_number <- function(self, ...) {
  UseMethod("plot_meta_number", self)
}

#' Plot distribution as circles
#'
#' @param self Model object
#' @param ... Extra arguments for methods
#'
#' @return A ggplot object
#'
#' @examples
#' model <- Model_Gompertz_resection(
#'   alpha = 0.02, mu = 5e-9, gamma = 0.67, K = 1e12,
#'   data = breast_simple
#' )
#' # Predicted and observed metastases drawn as circles, 3 years after diagnosis
#' plot_meta_distrib_circle(model, time = 1095)
#'
#' @export
plot_meta_distrib_circle <- function(self, ...) {
  UseMethod("plot_meta_distrib_circle", self)
}


#' Plot the predicted and observed cumulative size distributions
#'
#' @param self [ModelObject] Model object, with tumor data
#' @param ... Extra arguments for methods
#'
#' @return A ggplot object
#'
#' @examples
#' model <- Model_Gompertz_resection(
#'   alpha = 0.02, mu = 5e-9, gamma = 0.67, K = 1e12,
#'   data = breast_simple
#' )
#' plot_cumulative_size_distribution(model, time = 1095)
#'
#' @export
plot_cumulative_size_distribution <- function(self, ...) {
  UseMethod("plot_cumulative_size_distribution", self)
}

#' Plot the natural history of the primary tumor and its metastases
#'
#' Plots the size of the primary tumor and of the metastases it seeds from the birth of the primary tumor (see [natural_history()]). Arrows mark the seeding of each metastasis (`show_seeding`): solid for a metastasis born before diagnosis, dashed after. Curves are solid before diagnosis and dashed after, and the period before diagnosis is shaded.
#'
#' @param self \[ModelObject\] Model object
#' @param ... Extra arguments for methods
#'
#' @return A ggplot object
#'
#' @seealso [natural_history()]
#'
#' @examples
#' model <- Model_Gompertz_power_law(alpha = 0.03, mu = 1.5e-4, gamma = 0.1)
#'
#' # Untreated tumor, diagnosed 5 years after its birth (no data needed)
#' plot_natural_history(model, t_max = 8 * 365, t_diag = 5 * 365)
#'
#' scenarios <- list(
#'   "Uncontrolled growth" = identity,
#'   "Partial resection" = function(m) {
#'     with_resection(m, complete = FALSE, remaining_fraction_value = 0.05^(1/3))
#'   },
#'   "Surgical resection" = function(m) with_resection(m)
#' )
#'
#' # Primary tumor in the three scenarios, metastases of the uncontrolled one
#' plot_natural_history(model, t_max = 8.5 * 365, t_diag = 5 * 365 + 110, scenarios = scenarios)
#'
#' # One panel per scenario, each with its own metastases
#' plot_natural_history(
#'   model, t_max = 8.5 * 365, t_diag = 5 * 365 + 110,
#'   scenarios = scenarios, seeding = names(scenarios)
#' )
#'
#' @export
plot_natural_history <- function(self, ...) {
  UseMethod("plot_natural_history", self)
}
