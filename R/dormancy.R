#' Create Dormancy Specification
#'
#' Creates a dormancy specification for use with [FunctionImpl_Dormancy()].
#'
#' @param tau_idx [integer] Parameter index for dormancy duration
#'
#' @return [list] A dormancy specification with tau_idx field
#'
#' @keywords internal
#' @export
DormancySpec <- function(tau_idx) {
  list(tau_idx = tau_idx)
}


#' Add Dormancy to Any Growth Model
#'
#' Wraps a GrowthSubModel with dormancy behavior. The tumor remains at initial size
#' during the dormancy period tau before resuming normal growth.
#'
#' @param self [GrowthSubModel] Base growth model to wrap
#' @param tau_idx [integer] Parameter index where tau (dormancy duration) will be stored
#' @param ... Additional arguments for methods
#'
#' @return [GrowthSubModel] A new GrowthSubModel with dormancy behavior.
#'   The new model has an additional parameter for dormancy duration.
#'
#' @details
#' This function implements the decorator pattern for growth models:
#' - The base growth model is wrapped with dormancy logic
#' - The wrapper IS-A GrowthSubModel, so it works everywhere GrowthSubModel is expected
#' - Wrappers can be composed (stacked): `with_resection(with_dormancy(base))`
#'
#' Dormancy logic:
#' - Growth function: `base_growth(x - tau, ...)` - age is shifted by dormancy period
#' - Time function: `base_time(x, ...) + tau` - dormancy is added to result
#'
#' @seealso [with_resection()] for resection wrapper, [GrowthSubModel]
#'
#' @examples
#' # Dormancy duration stored at parameter index 3 (alpha and K are 1 and 2)
#' base <- Growth_Gompertz_alpha_K(c(1, 2))
#' dormant <- with_dormancy(base, tau_idx = 3)
#' pt <- as.GrowthPT(dormant)
#' pt
#'
#' # Size 50, 150 and 250 days after birth, with a dormancy of 100 days
#' growth(dormant, c(50, 150, 250), param = c(0.02, 1e12, 100))
#'
#' # Composition: dormancy, then resection at day 200 (index 4)
#' dormant_resected <- with_resection(dormant, t_resection_idx = 4)
#' growth(dormant_resected, c(150, 250), param = c(0.02, 1e12, 100, 200))
#'
#' # On a whole model, the indices are managed automatically: see with_dormancy()
#'
#' @export
with_dormancy.GrowthSubModel <- function(self, tau_idx, ...) {
  .check_arg(self, "GrowthSubModel")
  .check_arg(tau_idx, "numeric")
  .validate(tau_idx, .validate_length)

  local_tau_idx <- as.integer(self$parameters$number + 1)

  # Create dormancy spec
  spec <- DormancySpec(local_tau_idx)

  growth_f <- self$growth_f
  time_f <- self$time_f
  growth_impl <- growth_f$f
  time_impl <- time_f$f

  # Create wrapped FunctionImpl objects
  new_growth_impl <- FunctionImpl_Dormancy(growth_impl, time_impl, spec, is_growth = TRUE)
  new_time_impl <- FunctionImpl_Dormancy(growth_impl, time_impl, spec, is_growth = FALSE)

  # Extend parameters with dormancy param
  base_params <- self$parameters
  new_params <- .extend_parameters_for_dormancy(base_params, tau_idx)

  # Extract for reuse (avoid deep access)
  new_param_count <- new_params$number

  # Create new ModelFunctions with updated parameter count
  new_growth_f <- ModelFunction(
    name = paste0(growth_f$name, " with dormancy"),
    parameters_number = new_param_count,
    result_dim = growth_f$result_dim,
    extra_args = growth_f$extra_args,
    f = new_growth_impl
  )

  new_time_f <- ModelFunction(
    name = paste0(time_f$name, " with dormancy"),
    parameters_number = new_param_count,
    result_dim = time_f$result_dim,
    extra_args = time_f$extra_args,
    f = new_time_impl
  )

  # Create new GrowthSubModel
  GrowthSubModel(
    name = paste0(self$name, " with dormancy"),
    parameters = new_params,
    growth_f = new_growth_f,
    time_f = new_time_f,
    ode = self$ode
  )
}


#' @rdname with_dormancy
#' @export
with_dormancy.GrowthPT <- function(self, ...) {
  pt_dim <- self$pt_dim
  pt_dimnames <- self$pt_dimnames
  extra_classes <- setdiff(class(self), c("GrowthPT", "GrowthSubModel", "SubModel"))
  result <- with_dormancy.GrowthSubModel(self, ...)
  result <- as.GrowthPT(result, pt_dim = pt_dim, pt_dimnames = pt_dimnames)
  class(result) <- c("GrowthPT", extra_classes, "GrowthSubModel", "SubModel")
  result
}


#' @rdname with_dormancy
#' @export
with_dormancy.GrowthMeta <- function(self, ...) {
  # Delegate to GrowthSubModel method, then restore the GrowthMeta subclass
  # (with_dormancy.GrowthSubModel always returns a plain GrowthSubModel).
  # Also restore any model-specific subclass — see with_dormancy.GrowthPT.
  indep_growth <- self$indep_growth
  extra_classes <- setdiff(class(self), c("GrowthMeta", "GrowthSubModel", "SubModel"))
  result <- with_dormancy.GrowthSubModel(self, ...)
  result <- as.GrowthMeta(result, indep_growth = indep_growth)
  class(result) <- c("GrowthMeta", extra_classes, "GrowthSubModel", "SubModel")
  result
}


#' @rdname with_dormancy
#' @param target [character] Which submodel(s) to apply dormancy: "pt", "meta", or "both"
#' @param tau_idx [integer] Manual parameter index (optional, for advanced use)
#' @param tau_value [numeric] Initial value for tau parameter (default: 100 days)
#' @param shared_tau [logical] When target="both", share single tau parameter (default: FALSE)
#' @export
with_dormancy.ModelObject <- function(
  self,
  target = c("pt", "meta", "both"),
  tau_idx = NULL,
  tau_value = 100,
  shared_tau = FALSE,
  ...
) {
  # Validate arguments
  target <- match.arg(target)
  .check_arg(shared_tau, "logical")
  .validate(shared_tau, .validate_length)
  .check_arg(tau_value, "numeric")

  if (shared_tau && target != "both") {
    cli::cli_abort(c(
      "{.arg shared_tau} = {.val TRUE} only valid when {.arg target} = {.val both}",
      "i" = "You specified {.arg target} = {.val {target}}"
    ))
  }

  # Handle vector tau_value when target = "both"
  if (target == "both" && !shared_tau && length(tau_value) == 2) {
    # User provided separate values for PT and meta - must be named
    if (is.null(names(tau_value)) || !all(c("pt", "meta") %in% names(tau_value))) {
      cli::cli_abort(c(
        "When {.arg tau_value} has length 2, it must be a named vector",
        "x" = "You provided: {.val {tau_value}}",
        "i" = "Use: {.code c(pt = 100, meta = 150)}"
      ))
    }
    tau_value_pt <- tau_value["pt"]
    tau_value_meta <- tau_value["meta"]
  } else if (target == "both" && !shared_tau && length(tau_value) == 1) {
    # Use same value for both
    tau_value_pt <- tau_value
    tau_value_meta <- tau_value
  } else if (length(tau_value) != 1) {
    cli::cli_abort(c(
      "{.arg tau_value} must be length 1 or 2",
      "x" = "You provided length {length(tau_value)}",
      "i" = "Use a single value or {.code c(pt = ..., meta = ...)} when {.arg target} = {.val both}"
    ))
  } else {
    tau_value_pt <- tau_value
    tau_value_meta <- tau_value
  }

  # Determine which submodels to wrap
  apply_to_pt <- target %in% c("pt", "both")
  apply_to_meta <- target %in% c("meta", "both")

  # Calculate indices and extend parameters_value
  if (is.null(tau_idx)) {
    # Automatic index allocation
    next_idx <- length(self$parameters_value) + 1

    if (target == "both" && shared_tau) {
      # Single shared tau parameter
      tau_idx_pt <- next_idx
      tau_idx_meta <- next_idx
      self$parameters_value <- c(self$parameters_value, tau_value)
    } else if (target == "both") {
      # Separate tau for pt and meta (can have different values)
      tau_idx_pt <- next_idx
      tau_idx_meta <- next_idx + 1
      self$parameters_value <- c(self$parameters_value, tau_value_pt, tau_value_meta)
    } else if (apply_to_pt) {
      tau_idx_pt <- next_idx
      tau_idx_meta <- NULL
      self$parameters_value <- c(self$parameters_value, tau_value_pt)
    } else {  # apply_to_meta
      tau_idx_pt <- NULL
      tau_idx_meta <- next_idx
      self$parameters_value <- c(self$parameters_value, tau_value_meta)
    }

  } else {
    # Manual index specification
    if (tau_idx > length(self$parameters_value)) {
      cli::cli_abort(c(
        "Specified {.arg tau_idx} exceeds current parameter vector length",
        "x" = "tau_idx = {tau_idx}, but parameters_value has length {length(self$parameters_value)}",
        "i" = "Use automatic allocation or extend {.field parameters_value} first"
      ))
    }

    tau_idx_pt <- if (apply_to_pt) tau_idx else NULL
    tau_idx_meta <- if (apply_to_meta) tau_idx else NULL
  }

  # Apply dormancy wrapper to target submodels
  if (apply_to_pt) {
    self$pt_growth <- with_dormancy(self$pt_growth, tau_idx = tau_idx_pt)
  }

  if (apply_to_meta) {
    self$meta_growth <- with_dormancy(self$meta_growth, tau_idx = tau_idx_meta)

    # If shared tau, mark meta's tau as PARAM_TYPE_SHARED
    if (target == "both" && shared_tau) {
      # Extract to local variables to avoid deep access
      tau_param_name <- "tau"
      meta_growth <- self$meta_growth
      meta_params <- meta_growth$parameters

      param_idx <- meta_params$idx
      if (tau_param_name %in% names(param_idx)) {
        meta_params$type[tau_param_name] <- PARAM_TYPE_SHARED
        meta_params$status[tau_param_name] <- NA
        meta_growth$parameters <- meta_params
        self$meta_growth <- meta_growth
      }
    }
  }

  # Return self for pipe chaining
  return(self)
}


#' Extend Parameters for Dormancy
#'
#' Internal function to extend a ParameterObject with the dormancy parameter.
#'
#' @param base_params [ParameterObject] Base parameters
#' @param tau_idx [integer] Index for tau (dormancy) parameter
#'
#' @return [ParameterObject] Extended parameter object
#'
#' @keywords internal
.extend_parameters_for_dormancy <- function(base_params, tau_idx) {
  # Get base parameter info using accessor functions
  base_names <- get_param_names(base_params)
  base_idx <- get_param_idx(base_params)
  base_type <- get_param_type(base_params)
  base_status <- get_param_status(base_params)

  # Convert base bounds from internal format to constructor format
  base_bounds <- list()
  optim_statuses <- c(PARAM_STATUS_OPTIM, PARAM_STATUS_OPTIM_LOG,
                      PARAM_STATUS_OPTIM_LOGIT, PARAM_STATUS_OPTIM_PROBIT)

  # Direct access to the bounds of the ParameterObject
  param_bounds <- base_params$bounds

  for (name in base_names) {
    if (base_status[name] %in% optim_statuses && base_type[name] == PARAM_TYPE_OWNED) {
      lb <- param_bounds$lower[name]
      ub <- param_bounds$upper[name]
      # Only add if bounds are not infinite on both sides
      if (!is.na(lb) && !is.na(ub) && (!is.infinite(lb) || !is.infinite(ub))) {
        base_bounds[[name]] <- c(lb, ub)
      }
    }
  }

  # New dormancy parameter (defaults to fixed, but optimizable)
  new_name <- "tau"
  new_idx <- tau_idx
  new_type <- PARAM_TYPE_OWNED
  new_status <- PARAM_STATUS_OPTIM  # Dormancy is typically optimized

  # Combine and create new ParameterObject
  ParameterObject(
    names = c(base_names, new_name),
    idx = c(base_idx, new_idx),
    type = c(base_type, new_type),
    status = c(base_status, new_status),
    bounds = base_bounds
  )
}
