#' GrowthPT
#'
#' Creates an Object of class GrowthPT. This object represents a growth
#' submodel for the primary tumor.
#'
#' @param name \[character\] Name of the submodel
#' @param parameters [ParameterObject] Parameters info of the submodel
#' @param growth_f [ModelFunction] Function to compute the size of a tumor
#'   given the time: `V(t) = growth_f(t, param)`
#' @param time_f [ModelFunction] Function to compute the time needed to reach
#'   a certain size: `t(V) = time_f(V, param)`
#' @param pt_dim \[numeric\] Vector dimension of the Primary tumor state.
#'   Default is 1 (scalar size). **Note:** `pt_dim > 1` is scaffolding for future
#'   ODE support and is not yet implemented. Setting `pt_dim > 1` will cause
#'   `unimplemented()` errors at runtime. Use `supports_direct_integration()` on
#'   a ModelObject to check if the model uses only analytical components.
#' @param pt_dimnames \[character\] The names associated with the PT dimensions.
#'   Must be of length `pt_dim`. Default is "Vp" for volume.
#'
#' @return [GrowthPT] A newly constructed GrowthPT object (extends GrowthSubModel)
#'   with additional fields:
#'   - `pt_dim`: dimension of PT state vector
#'   - `pt_dimnames`: names for each dimension
#'
#' @details
#' GrowthPT specializes [GrowthSubModel] for primary tumor modeling. The primary
#' tumor is special because:
#' 1. It is the source of metastatic dissemination
#' 2. Its size at diagnosis (time 0) is typically observed
#' 3. It may have multi-dimensional state (for ODE models, not yet implemented)
#'
#' The `pt_dim` parameter allows for future extensions where the primary tumor
#' state is a vector (e.g., proliferating and quiescent compartments). Currently,
#' only `pt_dim = 1` is fully supported.
#'
#' Pre-built primary tumor growth models are available in the metamatsindiv package:
#' - `PTModel_Exponential()` for exponential growth
#' - `PTModel_Gompertz_alpha_K()` for Gompertz growth
#' - `PTModel_Logistic()` for logistic growth
#'
#' @seealso [GrowthMeta] for metastasis growth,
#'   [GrowthSubModel] for the base class,
#'   [as.GrowthPT()] for converting a GrowthSubModel to GrowthPT
#'
#' @examples
#' # Use a pre-built PT model (alpha and K at indices 1 and 2)
#' pt_model <- PTModel_Gompertz_alpha_K(idx = c(1, 2))
#' pt_model
#'
#' # Or convert a GrowthSubModel to GrowthPT
#' growth_model <- Growth_Gompertz_alpha_K(idx = c(1, 2))
#' pt_model <- as.GrowthPT(growth_model)
#'
#' @export
GrowthPT <- function(name, parameters, growth_f, time_f, pt_dim = 1, pt_dimnames = "Vp") {
  .check_arg(pt_dim, "numeric")
  .validate(pt_dim, .validate_length)

  .check_arg(pt_dimnames, "character")
  .validate(pt_dimnames, .validate_length, length = pt_dim)

  self <- GrowthSubModel(name, parameters, growth_f, time_f)

  self$pt_dim <- pt_dim
  self$pt_dimnames <- pt_dimnames
  class(self) <- c("GrowthPT", class(self))
  return(self)
}

#' @method as.GrowthPT GrowthSubModel
#' @export
as.GrowthPT.GrowthSubModel <- function(self, pt_dim = 1, pt_dimnames = "Vp", ...) {
  .check_arg(pt_dim, "numeric")
  .validate(pt_dim, .validate_length)

  .check_arg(pt_dimnames, "character")
  .validate(pt_dimnames, .validate_length, length = pt_dim)


  self$pt_dim <- pt_dim
  self$pt_dimnames <- pt_dimnames
  class(self) <- c("GrowthPT", class(self))
  return(self)
}

#' @export
toString.GrowthPT <- function(x, ...) {
  as.character(glue::glue("<GrowthPT> '{x$name}' ({x$parameters$number} parameters, dim={x$pt_dim})"))
}

#' @export
print.GrowthPT <- function(x, ...) {
  cat(toString(x))
  cat("\n")
  cat("  Growth function: ", x$growth_f$name, "\n")
  cat("  PT dimensions: ", x$pt_dim, " (", toString(x$pt_dimnames), ")\n", sep = "")
  cat("  Parameters: ", toString(x$parameters), "\n")
  invisible(x)
}

# Internal helpers for GrowthPT

#' Get PT dimension
#'
#' @param self [GrowthPT] The primary tumor growth model
#' @return \[integer\] The dimension of PT state vector
#' @keywords internal
.get_pt_dim <- function(self) {
  UseMethod(".get_pt_dim")
}

#' @keywords internal
.get_pt_dim.GrowthPT <- function(self) {
  self$pt_dim
}