#' GrowthMeta
#'
#' Creates an Object of class GrowthMeta. This object represents a growth
#' submodel for the metastases.
#'
#' @param name \[character\] Name of the submodel
#' @param parameters [ParameterObject] Parameters info of the submodel
#' @param growth_f [ModelFunction] Function to compute the size of a tumor
#'   given the time: `V(t) = growth_f(t, param)`
#' @param time_f [ModelFunction] Function to compute the time needed to reach
#'   a certain size: `t(V) = time_f(V, param)`
#' @param indep_growth \[logical\] If TRUE, metastases grow independently
#'   of each other and of the primary tumor. This is the common case and enables
#'   significant computational optimizations.
#'
#' @return [GrowthMeta] A newly constructed GrowthMeta object (extends GrowthSubModel)
#'   with additional field:
#'   - `indep_growth`: independence flag for optimization
#'
#' @details
#' GrowthMeta specializes [GrowthSubModel] for metastasis modeling. Metastases
#' are born at different times (determined by dissemination) and grow according
#' to the same growth law but starting from size 1 cell.
#'
#' **Independent vs. Dependent Growth:**
#'
#' The `indep_growth` parameter is crucial for computational efficiency:
#'
#' - `indep_growth = TRUE` (default, recommended): Each metastasis grows
#'   independently according to `V(t) = growth_f(t - t_birth, param)`. The
#'   framework can compute all metastasis sizes in parallel using vectorized
#'   operations. This is appropriate for most biological models.
#'
#' - `indep_growth = FALSE`: Metastasis growth may depend on other metastases
#'   or on the primary tumor state. This requires ODE-style integration (not
#'   yet implemented) and is much more computationally expensive.
#'
#' Pre-built metastasis growth models are available in the metamatsindiv package:
#' - `MetaModel_Exponential()` for exponential growth
#' - `MetaModel_Gompertz_alpha_K()` for Gompertz growth
#' - `MetaModel_Logistic()` for logistic growth
#'
#' @seealso [GrowthPT] for primary tumor growth,
#'   [GrowthSubModel] for the base class,
#'   [as.GrowthMeta()] for converting a GrowthSubModel to GrowthMeta
#'
#' @examples
#' # Use a pre-built metastasis model, sharing alpha and K with the primary tumor
#' meta_model <- MetaModel_Gompertz_alpha_K(idx = c(1, 2), type = "shared", status = NA)
#' meta_model
#'
#' # Or convert a GrowthSubModel to GrowthMeta
#' growth_model <- Growth_Gompertz_alpha_K(idx = c(1, 2))
#' meta_model <- as.GrowthMeta(growth_model, indep_growth = TRUE)
#'
#' @export
GrowthMeta <- function(name, parameters, growth_f, time_f, indep_growth) {
  .check_arg(indep_growth, "logical")
  .validate(indep_growth, .validate_length)

  self <- GrowthSubModel(name, parameters, growth_f, time_f)

  self$indep_growth <- indep_growth
  class(self) <- c("GrowthMeta", class(self))
  return(self)
}

#' @method as.GrowthMeta GrowthSubModel
#' @export
as.GrowthMeta.GrowthSubModel <- function(self, indep_growth = TRUE, ...) {
  .check_arg(indep_growth, "logical")
  .validate(indep_growth, .validate_length)

  self$indep_growth <- indep_growth
  class(self) <- c("GrowthMeta", class(self))
  return(self)
}

#' @export
toString.GrowthMeta <- function(x, ...) {
  indep <- if (x$indep_growth) "independent" else "dependent"
  as.character(glue::glue("<GrowthMeta> '{x$name}' ({x$parameters$number} parameters, {indep})"))
}

#' @export
print.GrowthMeta <- function(x, ...) {
  cat(toString(x))
  cat("\n")
  cat("  Growth function: ", x$growth_f$name, "\n")
  cat("  Independent growth: ", x$indep_growth, "\n")
  cat("  Parameters: ", toString(x$parameters), "\n")
  invisible(x)
}