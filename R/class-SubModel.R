#' SubModel
#'
#' Creates an Object of class SubModel. This class represents the common part
#' of a submodel (dissemination model or growth model).
#'
#' @param name \[character\] Name of the submodel
#' @param parameters [ParameterObject] Parameters info of the submodel
#'
#' @return [SubModel] A newly constructed SubModel object containing:
#'   - `name`: human readable submodel name
#'   - `parameters`: ParameterObject with parameter metadata
#'
#' @details
#' SubModel is the base class for all submodel types in the metamatsindiv framework.
#' It provides a common interface for parameter management through delegation
#' to its embedded ParameterObject. All parameter-related methods (get/set bounds,
#' optimization status, etc.) are delegated to the internal ParameterObject.
#'
#' SubModel is typically not used directly; instead, use the specialized subclasses:
#' - [GrowthSubModel] for tumor growth models (further specialized as GrowthPT/GrowthMeta)
#' - [DissFunction] for dissemination models
#'
#' **Parameter Index System:**
#'
#' The parameter indices in the ParameterObject reference positions in the
#' global parameter vector of the parent [ModelObject]. This allows multiple
#' submodels to share parameters (same index = same parameter) or have
#' independent parameters (different indices).
#'
#' **Delegation Pattern:**
#'
#' SubModel delegates all parameter operations to its ParameterObject:
#' - `get_idx_optim()` -> `get_idx_optim(self$parameters)`
#' - `set_param_optim()` -> `set_param_optim(self$parameters, ...)`
#' - `get_param_bounds()` -> `get_param_bounds(self$parameters, ...)`
#' - etc.
#'
#' @seealso [ParameterObject] for parameter management,
#'   [GrowthSubModel] for growth models,
#'   [DissFunction] for dissemination models,
#'   [ModelObject] for the complete model
#'
#' @examples
#' # Create a simple submodel (typically use specialized subclasses instead)
#' params <- ParameterObject(
#'   names = c("rate"),
#'   idx = 1,
#'   type = "owned",
#'   status = "optim"
#' )
#' submodel <- SubModel(name = "Simple model", parameters = params)
#' submodel
#'
#' # Access parameter bounds via delegation
#' get_param_bounds(submodel)
#'
#' @export
SubModel <- function(name, parameters){
  .check_arg(name, "character")
  .validate(name, .validate_length)

  .check_arg(parameters, "ParameterObject")

  self <- list(
    name = name,
    parameters = parameters
  )
  class(self) <- "SubModel"
  return(self)
}


#' @rdname set_param_idx
#' @export
set_param_idx.SubModel <- function(self, idx, ...) {
  .check_arg(self, "SubModel")
  .check_arg(idx, "numeric")
  .validate(idx, .validate_index)

  self$parameters$idx <- idx
  invisible(self)
}

#' @rdname get_idx_optim
#' @export
get_idx_optim.SubModel <- function(self, ...) {
  get_idx_optim(self$parameters)
}

#' @rdname get_idx_optim_log
#' @export
get_idx_optim_log.SubModel <- function(self, ...) {
  get_idx_optim_log(self$parameters)
}

#' @rdname get_idx_optim_logit
#' @export
get_idx_optim_logit.SubModel <- function(self, ...) {
  get_idx_optim_logit(self$parameters)
}

#' @rdname get_idx_optim_probit
#' @export
get_idx_optim_probit.SubModel <- function(self, ...) {
  get_idx_optim_probit(self$parameters)
}

#' @export
set_param_optim.SubModel <- function(self, ...) {
  self$parameters <- set_param_optim(self$parameters, ...)

  return(self)
}

#' @rdname check_parameters_inbounds
#' @export 
check_parameters_inbounds.SubModel <- function(self, values, ...) {
  check_parameters_inbounds(self$parameters, values)
} 

#' @rdname set_param_bounds
#' @export 
set_param_bounds.SubModel <- function(self, ...) {
  self$parameters <- set_param_bounds(self$parameters, ...)

  self
}

#' @rdname get_param_bounds
#' @export
get_param_bounds.SubModel <- function(self, ...) {
  get_param_bounds(self$parameters, ...)
}

#' @rdname get_parameters
#' @export
get_parameters.SubModel <- function(self, ...) {
  self$parameters
}

#' @export
toString.SubModel <- function(x, ...) {
  as.character(glue::glue("<SubModel> '{x$name}' ({x$parameters$number} parameters)"))
}

#' @export
print.SubModel <- function(x, ...) {
  cat(toString(x))
  cat("\n")
  cat("  Parameters: ", toString(x$parameters), "\n")
  invisible(x)
}
