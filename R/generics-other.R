#' Call for function object
#'
#' @param self Function object to call
#' @param x [numeric] First argument of the function
#' @param param [numeric] Parameter vector
#' @param birth_time [numeric] Birth time(s) for clinical time computation
#' @param t_diag [numeric] Diagnosis time for clinical time computation
#' @param ... Extra arguments for methods
#'
#' @return The result of the function call
#'
.call <- function(self, x, param, birth_time = NA, t_diag = NA, ...) {
  UseMethod(".call", self)
}


#' Compute size at a given time
#'
#' Computes tumor size as a function of time using the growth model.
#'
#' @param self \[GrowthSubModel\] or \[ModelObject\] The growth model
#' @param x \[numeric\] Time value(s) at which to compute size
#' @param birth_time \[numeric\] Birth time of the tumor. Only used by
#'   clinical-time-dependent components (e.g. resection); ignored otherwise.
#'   Default `NA`.
#' @param t_diag \[numeric\] Time of diagnosis. Only used by
#'   clinical-time-dependent components (e.g. resection); ignored otherwise.
#'   Default `NA`.
#' @param ... Additional arguments passed to methods
#'
#' @return \[numeric\] Tumor size(s) at the specified time(s)
#'
#' @seealso [time_to_growth()] for the inverse function
#'
#' @examples
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12, data = breast_simple)
#' t_diag <- get_t_diag(model)
#'
#' # PT diameter (mm) halfway to diagnosis and at diagnosis (simulation time, from PT birth)
#' cell2diam(growth(model, c(t_diag / 2, t_diag)))
#'
#' # Size (cells) of a metastasis 100 days and 1 year after its birth
#' growth(model, c(100, 365), type = "meta")
#'
#' @export
growth <- function(self, x, birth_time = NA, t_diag = NA, ...) {
  UseMethod("growth", self)
}

#' Compute time to reach a given size
#'
#' Computes the time required to reach a given tumor size using the inverse
#' growth function.
#'
#' @param self \[GrowthSubModel\] or \[ModelObject\] The growth model
#' @param x \[numeric\] Target size value(s)
#' @param birth_time \[numeric\] Birth time of the tumor. Only used by
#'   clinical-time-dependent components (e.g. resection); ignored otherwise.
#'   Default `NA`.
#' @param t_diag \[numeric\] Time of diagnosis. Only used by
#'   clinical-time-dependent components (e.g. resection); ignored otherwise.
#'   Default `NA`.
#' @param ... Additional arguments passed to methods
#'
#' @return \[numeric\] Time(s) to reach the specified size(s)
#'
#' @seealso [growth()] for the forward function
#'
#' @examples
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12, data = breast_simple)
#'
#' # Age of the PT (days) when it reaches 5 mm and 10 mm in diameter
#' time_to_growth(model, diam2cell(c(5, 10)))
#'
#' @export
time_to_growth <- function(self, x, birth_time = NA, t_diag = NA, ...) {
  UseMethod("time_to_growth", self)
}

#' Get distribution of metastases at a given time
#'
#' Computes the predicted size distribution of metastases at a given clinical time.
#'
#' @param self \[ModelObject\] Model object
#' @param t \[numeric\] Clinical time (days from diagnosis)
#' @param ... Additional arguments passed to methods (e.g., `min_size`,
#'   `panel_width`, `max_births`)
#'
#' @return \[numeric\] Vector of metastasis sizes
#'
#' @seealso [meta_birth_times()], [plot_meta_distrib()]
#'
#' @examples
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12, data = breast_simple)
#'
#' # Diameters (mm) of the metastases predicted 1 year after diagnosis
#' sizes <- cell2diam(meta_distrib(model, t = 365))
#' length(sizes)
#' summary(sizes)
#'
#' @export
meta_distrib <- function(self, t, ...) {
  UseMethod("meta_distrib")
}

#' Compute time of metastases seeding
#'
#' Computes the birth times of metastases based on the dissemination model.
#'
#' @param self \[ModelObject\] Model object
#' @param ... Additional arguments passed to methods (e.g., `t_max`,
#'   `panel_width`, `max_births`). `max_births` (default 1e6) is the largest
#'   number of birth times returned; above it the call errors (class
#'   `err_too_many_births`) instead of allocating the vector.
#'
#' @return \[numeric\] Vector of metastasis birth times
#'
#' @seealso [meta_distrib()], [compute_metastasis_count()]
#'
#' @examples
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12, data = breast_simple)
#'
#' # Birth times (simulation time, from PT birth) of the metastases seeded before diagnosis
#' births <- meta_birth_times(model, t_max = get_t_diag(model))
#' length(births)
#' head(births)
#'
#' @export
meta_birth_times <- function(self, ...) {
  UseMethod("meta_birth_times", self)
}

#' Ensure minimal tumor data exists
#'
#' Internal validation function that checks if minimal tumor data is present.
#'
#' @param self \[ModelObject\] or \[DataIndiv\] object
#' @param ... Additional arguments passed to methods
#'
#' @return NULL (called for side effects, throws error if validation fails)
#'
#' @keywords internal
#' @export
.minimal_tumor_data <- function(self, ...) {
  UseMethod(".minimal_tumor_data", self)
}

#' Ensure minimal PT data exists
#'
#' Internal validation function that checks if minimal primary tumor data is present.
#'
#' @param self \[ModelObject\] or \[DataIndiv\] object
#' @param ... Additional arguments passed to methods
#'
#' @return NULL (called for side effects, throws error if validation fails)
#'
#' @keywords internal
#' @export
.minimal_pt_data <- function(self, ...) {
  UseMethod(".minimal_pt_data", self)
}

#' Ensure that parameters are in the specified bounds
#'
#' Validates that all parameter values are within their specified bounds.
#'
#' @param self \[ModelObject\] or \[SubModel\] object
#' @param values \[numeric\] Parameter values to check (for SubModel methods)
#' @param ... Additional arguments passed to methods
#'
#' @return NULL (called for side effects, throws error if validation fails)
#'
#' @seealso [get_param_bounds()], [set_param_bounds()]
#'
#' @export
check_parameters_inbounds <- function(self, ...) {
  UseMethod("check_parameters_inbounds", self)
}

#' Add resection to a growth model
#'
#' Wraps a growth model with resection behavior. The tumor is either completely
#' removed (size = 0) or partially resected (diameter reduced) at the resection time.
#'
#' @param self \[GrowthSubModel\], \[GrowthPT\], \[GrowthMeta\], or \[ModelObject\]
#'   Growth model to wrap
#' @param ... Additional arguments passed to methods
#'
#' @return Modified growth model with resection behavior
#'
#' @seealso [with_dormancy()] for adding dormancy behavior
#'
#' @examples
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12, data = breast_simple)
#'
#' # PT removed at diagnosis
#' resected <- with_resection(model, target = "pt", t_resection_value = 0)
#'
#' # Partial resection at diagnosis, leaving 30% of the PT diameter
#' partial <- with_resection(
#'   model,
#'   target = "pt",
#'   complete = FALSE,
#'   t_resection_value = 0,
#'   remaining_fraction_value = 0.3
#' )
#'
#' # PT removed at diagnosis, metastases 100 days later
#' both <- with_resection(model, target = "both", t_resection_value = c(pt = 0, meta = 100))
#'
#' @export
with_resection <- function(self, ...) {
  UseMethod("with_resection", self)
}

#' Add dormancy to a growth model
#'
#' Wraps a growth model with dormancy behavior. The tumor experiences a dormancy
#' period (tau) where growth is delayed.
#'
#' @param self \[GrowthSubModel\], \[GrowthPT\], \[GrowthMeta\], or \[ModelObject\]
#'   Growth model to wrap
#' @param ... Additional arguments passed to methods
#'
#' @return Modified growth model with dormancy behavior
#'
#' @seealso [with_resection()] for adding resection behavior
#'
#' @examples
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12, data = breast_simple)
#'
#' # Metastases dormant for 150 days after their birth
#' dormant <- with_dormancy(model, target = "meta", tau_value = 150)
#'
#' # Different dormancy durations for the PT and the metastases
#' dormant_both <- with_dormancy(model, target = "both", tau_value = c(pt = 100, meta = 150))
#'
#' # One dormancy duration shared by the PT and the metastases
#' dormant_shared <- with_dormancy(model, target = "both", tau_value = 100, shared_tau = TRUE)
#'
#' # Chained with a resection of the PT at diagnosis
#' resected_dormant <- model %>%
#'   with_resection(target = "pt", t_resection_value = 0) %>%
#'   with_dormancy(target = "meta", tau_value = 150)
#'
#' @export
with_dormancy <- function(self, ...) {
  UseMethod("with_dormancy", self)
}
#' Natural history of the primary tumor and its metastases
#'
#' Computes the size over time of the primary tumor and of every metastasis it seeds, from the birth of the primary tumor, under one or several treatment scenarios.
#'
#' @param self \[ModelObject\] Model object
#' @param ... Additional arguments passed to methods (e.g., `t_max`, `scenarios`, `t_diag`)
#'
#' @return \[tibble\] One row per tumor and time, with columns `scenario`, `t_diag` (time of diagnosis of the scenario), `tumor_id` (0 for the primary tumor, then the metastases in order of birth), `tumor_type` (`"PT"` or `"meta"`), `birth_time`, `phase` (`"pre"` or `"post"`: before or after diagnosis; the time of diagnosis belongs to both phases so that the two parts of a curve connect), `time` (simulation time), `size` (cells) and `parent_size` (size of the primary tumor when the metastasis was seeded). Times are in simulation time (days from the birth of the primary tumor).
#'
#' @seealso [plot_natural_history()], [meta_birth_times()], [with_resection()]
#'
#' @examples
#' model <- Model_Gompertz_power_law(alpha = 0.03, mu = 1.5e-4, gamma = 0.1)
#'
#' # Untreated, or primary tumor removed at diagnosis
#' history <- natural_history(
#'   model,
#'   t_max = 8 * 365,
#'   t_diag = 5 * 365,
#'   scenarios = list(untreated = identity, resection = function(m) with_resection(m))
#' )
#' # Number of metastases seeded in each scenario
#' tapply(history$tumor_id, history$scenario, max)
#'
#' @export
natural_history <- function(self, ...) {
  UseMethod("natural_history", self)
}
