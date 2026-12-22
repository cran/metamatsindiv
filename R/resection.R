#' Resection Type Constants
#'
#' Constants defining resection types for use in [with_resection()].
#'
#' @details
#' - `RESECTION_COMPLETE`: Complete resection, tumor size = 0 after t_resection
#' - `RESECTION_PARTIAL`: Partial resection, tumor diameter reduced by remaining_fraction
#'
#' @examples
#' RESECTION_COMPLETE
#' RESECTION_PARTIAL
#'
#' @name resection-constants
#' @rdname resection-constants
NULL

#' @rdname resection-constants
#' @export
RESECTION_COMPLETE <- 1L

#' @rdname resection-constants
#' @export
RESECTION_PARTIAL <- 2L


#' Create Resection Specification
#'
#' Creates a resection specification for use with [FunctionImpl_Resection()].
#'
#' @param type [integer] Resection type: RESECTION_COMPLETE or RESECTION_PARTIAL
#' @param t_resection_idx [integer] Parameter index for resection time
#' @param remaining_fraction_idx [integer] Parameter index for remaining fraction
#'   (only used for RESECTION_PARTIAL, default NA)
#'
#' @return [list] A resection specification with type, t_resection_idx, and
#'   remaining_fraction_idx fields
#'
#' @keywords internal
#' @export
ResectionSpec <- function(type, t_resection_idx, remaining_fraction_idx = NA_integer_) {
  list(
    type = type,
    t_resection_idx = t_resection_idx,
    remaining_fraction_idx = remaining_fraction_idx
  )
}


#' Add Resection to Any Growth Model
#'
#' Wraps a GrowthSubModel with resection behavior. The tumor is either completely
#' removed (size = 0) or partially resected (diameter reduced) at the resection time.
#'
#' @param self [GrowthSubModel] Base growth model to wrap
#' @param t_resection_idx [integer] Parameter index where t_resection will be stored
#' @param complete [logical] If TRUE, complete resection (size = 0 after t_resection).
#'   If FALSE, partial resection (default TRUE)
#' @param remaining_fraction_idx [integer] Parameter index for remaining fraction
#'   (required if complete = FALSE)
#' @param ... Additional arguments for methods
#'
#' @return [GrowthSubModel] A new GrowthSubModel with resection behavior.
#'   The new model has additional parameters for resection.
#'
#' @details
#' This function implements the decorator pattern for growth models:
#' - The base growth model is wrapped with resection logic
#' - The wrapper IS-A GrowthSubModel, so it works everywhere GrowthSubModel is expected
#' - Wrappers can be composed (stacked): `with_resection(with_dormancy(base))`
#'
#' For complete resection:
#' - Before t_resection: normal growth
#' - After t_resection: size = 0
#'
#' For partial resection:
#' - Before t_resection: normal growth
#' - After t_resection: diameter reduced by remaining_fraction
#'   (new_volume = diam2cell(cell2diam(volume_at_resection) * remaining_fraction))
#'
#' @seealso [with_dormancy()] for dormancy wrapper, [GrowthSubModel]
#'
#' @examples
#' # Complete resection, time stored at parameter index 3 (alpha and K are 1 and 2)
#' base <- Growth_Gompertz_alpha_K(c(1, 2))
#' resected <- with_resection(base, t_resection_idx = 3)
#' pt <- as.GrowthPT(resected)
#' pt
#'
#' # Partial resection at day 200, leaving half of the diameter (index 4)
#' partial <- with_resection(
#'   base,
#'   t_resection_idx = 3,
#'   complete = FALSE,
#'   remaining_fraction_idx = 4
#' )
#' growth(partial, c(100, 300), param = c(0.02, 1e12, 200, 0.5))
#'
#' # On a whole model, the indices are managed automatically: see with_resection()
#'
#' @export
with_resection.GrowthSubModel <- function(self, t_resection_idx, complete = TRUE,
                                          remaining_fraction_idx = NULL, ...) {
  .check_arg(self, "GrowthSubModel")
  .check_arg(t_resection_idx, "numeric")
  .validate(t_resection_idx, .validate_length)
  .check_arg(complete, "logical")
  .validate(complete, .validate_length)

  if (!complete && is.null(remaining_fraction_idx)) {
    stop("remaining_fraction_idx is required for partial resection")
  }

  local_t_resection_idx <- as.integer(self$parameters$number + 1)
  local_remaining_fraction_idx <- as.integer(self$parameters$number + 2)

  # Create resection spec
  spec <- if (complete) {
    ResectionSpec(RESECTION_COMPLETE, local_t_resection_idx)
  } else {
    .check_arg(remaining_fraction_idx, "numeric")
    .validate(remaining_fraction_idx, .validate_length)
    ResectionSpec(RESECTION_PARTIAL, local_t_resection_idx,
                  local_remaining_fraction_idx)
  }

  growth_f <- self$growth_f
  time_f <- self$time_f
  growth_impl <- growth_f$f
  time_impl <- time_f$f

  # Create wrapped FunctionImpl objects
  new_growth_impl <- FunctionImpl_Resection(growth_impl, time_impl, spec, is_growth = TRUE)
  new_time_impl <- FunctionImpl_Resection(growth_impl, time_impl, spec, is_growth = FALSE)

  # Extend parameters with resection params
  base_params <- self$parameters
  new_params <- .extend_parameters_for_resection(base_params, t_resection_idx,
                                                  complete, remaining_fraction_idx)

  # Extract for reuse (avoid deep access)
  new_param_count <- new_params$number

  # Create new ModelFunctions with updated parameter count
  new_growth_f <- ModelFunction(
    name = paste0(growth_f$name, " with resection"),
    parameters_number = new_param_count,
    result_dim = growth_f$result_dim,
    extra_args = growth_f$extra_args,
    f = new_growth_impl
  )

  new_time_f <- ModelFunction(
    name = paste0(time_f$name, " with resection"),
    parameters_number = new_param_count,
    result_dim = time_f$result_dim,
    extra_args = time_f$extra_args,
    f = new_time_impl
  )

  # Create new GrowthSubModel
  GrowthSubModel(
    name = paste0(self$name, " with resection"),
    parameters = new_params,
    growth_f = new_growth_f,
    time_f = new_time_f,
    ode = self$ode
  )
}


#' @rdname with_resection
#' @export
with_resection.GrowthPT <- function(self, ...) {
  pt_dim <- self$pt_dim
  pt_dimnames <- self$pt_dimnames
  extra_classes <- setdiff(class(self), c("GrowthPT", "GrowthSubModel", "SubModel"))
  result <- with_resection.GrowthSubModel(self, ...)
  result <- as.GrowthPT(result, pt_dim = pt_dim, pt_dimnames = pt_dimnames)
  class(result) <- c("GrowthPT", extra_classes, "GrowthSubModel", "SubModel")
  result
}


#' @rdname with_resection
#' @export
with_resection.GrowthMeta <- function(self, ...) {
  indep_growth <- self$indep_growth
  extra_classes <- setdiff(class(self), c("GrowthMeta", "GrowthSubModel", "SubModel"))
  result <- with_resection.GrowthSubModel(self, ...)
  result <- as.GrowthMeta(result, indep_growth = indep_growth)
  class(result) <- c("GrowthMeta", extra_classes, "GrowthSubModel", "SubModel")
  result
}


#' @rdname with_resection
#' @param target [character] Which submodel(s) to apply resection: "pt", "meta", or "both"
#' @param complete [logical] If TRUE, complete resection (size = 0 after t_resection).
#'   If FALSE, partial resection (default TRUE)
#' @param t_resection_idx [integer] Manual parameter index (optional, for advanced use)
#' @param remaining_fraction_idx [integer] Parameter index for remaining fraction
#'   (required if complete = FALSE)
#' @param t_resection_value [numeric] Initial value for t_resection parameter (default: 0)
#' @param remaining_fraction_value [numeric] Initial value for remaining_fraction (default: 0.5)
#' @export
with_resection.ModelObject <- function(
  self,
  target = c("pt", "meta", "both"),
  complete = TRUE,
  t_resection_idx = NULL,
  remaining_fraction_idx = NULL,
  t_resection_value = 0,
  remaining_fraction_value = 0.5,
  ...
) {
  # Validate arguments
  target <- match.arg(target)
  .check_arg(complete, "logical")
  .validate(complete, .validate_length)
  .check_arg(t_resection_value, "numeric")

  if (!complete) {
    .check_arg(remaining_fraction_value, "numeric")
  }

  # Handle vector t_resection_value when target = "both"
  if (target == "both" && length(t_resection_value) == 2) {
    # User provided separate values for PT and meta - must be named
    if (is.null(names(t_resection_value)) || !all(c("pt", "meta") %in% names(t_resection_value))) {
      cli::cli_abort(c(
        "When {.arg t_resection_value} has length 2, it must be a named vector",
        "x" = "You provided: {.val {t_resection_value}}",
        "i" = "Use: {.code c(pt = 0, meta = 100)}"
      ))
    }
    t_resection_value_pt <- t_resection_value["pt"]
    t_resection_value_meta <- t_resection_value["meta"]
  } else if (target == "both" && length(t_resection_value) == 1) {
    # Use same value for both
    t_resection_value_pt <- t_resection_value
    t_resection_value_meta <- t_resection_value
  } else if (length(t_resection_value) != 1) {
    cli::cli_abort(c(
      "{.arg t_resection_value} must be length 1 or 2",
      "x" = "You provided length {length(t_resection_value)}",
      "i" = "Use a single value or {.code c(pt = ..., meta = ...)} when {.arg target} = {.val both}"
    ))
  } else {
    t_resection_value_pt <- t_resection_value
    t_resection_value_meta <- t_resection_value
  }

  # Handle vector remaining_fraction_value when target = "both" and partial resection
  if (!complete) {
    if (target == "both" && length(remaining_fraction_value) == 2) {
      # User provided separate values for PT and meta - must be named
      if (is.null(names(remaining_fraction_value)) || !all(c("pt", "meta") %in% names(remaining_fraction_value))) {
        cli::cli_abort(c(
          "When {.arg remaining_fraction_value} has length 2, it must be a named vector",
          "x" = "You provided: {.val {remaining_fraction_value}}",
          "i" = "Use: {.code c(pt = 0.3, meta = 0.5)}"
        ))
      }
      remaining_fraction_value_pt <- remaining_fraction_value["pt"]
      remaining_fraction_value_meta <- remaining_fraction_value["meta"]
    } else if (target == "both" && length(remaining_fraction_value) == 1) {
      # Use same value for both
      remaining_fraction_value_pt <- remaining_fraction_value
      remaining_fraction_value_meta <- remaining_fraction_value
    } else if (length(remaining_fraction_value) != 1) {
      cli::cli_abort(c(
        "{.arg remaining_fraction_value} must be length 1 or 2",
        "x" = "You provided length {length(remaining_fraction_value)}",
        "i" = "Use a single value or {.code c(pt = ..., meta = ...)} when {.arg target} = {.val both}"
      ))
    } else {
      remaining_fraction_value_pt <- remaining_fraction_value
      remaining_fraction_value_meta <- remaining_fraction_value
    }
  } else {
    remaining_fraction_value_pt <- remaining_fraction_value
    remaining_fraction_value_meta <- remaining_fraction_value
  }

  # Determine which submodels to wrap
  apply_to_pt <- target %in% c("pt", "both")
  apply_to_meta <- target %in% c("meta", "both")

  # Calculate indices and extend parameters_value
  if (is.null(t_resection_idx)) {
    # Automatic index allocation
    next_idx <- length(self$parameters_value) + 1

    # Allocate indices for PT target
    if (apply_to_pt) {
      pt_t_resection_idx <- next_idx
      next_idx <- next_idx + 1

      if (!complete) {
        pt_remaining_fraction_idx <- next_idx
        next_idx <- next_idx + 1
      } else {
        pt_remaining_fraction_idx <- NULL
      }
    } else {
      pt_t_resection_idx <- NULL
      pt_remaining_fraction_idx <- NULL
    }

    # Allocate indices for meta target (if "both", use separate indices)
    if (apply_to_meta && target == "both") {
      meta_t_resection_idx <- next_idx
      next_idx <- next_idx + 1

      if (!complete) {
        meta_remaining_fraction_idx <- next_idx
        next_idx <- next_idx + 1
      } else {
        meta_remaining_fraction_idx <- NULL
      }
    } else if (apply_to_meta) {
      # target == "meta" only
      meta_t_resection_idx <- pt_t_resection_idx  # Will be NULL, so assign fresh
      if (is.null(meta_t_resection_idx)) {
        meta_t_resection_idx <- next_idx
        next_idx <- next_idx + 1
      }

      if (!complete) {
        meta_remaining_fraction_idx <- next_idx
        next_idx <- next_idx + 1
      } else {
        meta_remaining_fraction_idx <- NULL
      }
    } else {
      meta_t_resection_idx <- NULL
      meta_remaining_fraction_idx <- NULL
    }

    # Extend parameters_value with new parameter values
    new_values <- c()
    if (apply_to_pt) {
      new_values <- c(new_values, t_resection_value_pt)
      if (!complete) new_values <- c(new_values, remaining_fraction_value_pt)
    }
    if (apply_to_meta) {
      new_values <- c(new_values, t_resection_value_meta)
      if (!complete) new_values <- c(new_values, remaining_fraction_value_meta)
    }

    self$parameters_value <- c(self$parameters_value, new_values)

  } else {
    # Manual index specification (advanced users)
    # Validate indices don't exceed current vector length
    max_idx <- if (!complete && !is.null(remaining_fraction_idx)) {
      max(t_resection_idx, remaining_fraction_idx)
    } else {
      t_resection_idx
    }

    if (max_idx > length(self$parameters_value)) {
      cli::cli_abort(c(
        "Specified parameter indices exceed current parameter vector length",
        "x" = "Maximum index = {max_idx}, but parameters_value has length {length(self$parameters_value)}",
        "i" = "Use automatic allocation or extend {.field parameters_value} first"
      ))
    }

    pt_t_resection_idx <- if (apply_to_pt) t_resection_idx else NULL
    pt_remaining_fraction_idx <- if (apply_to_pt && !complete) remaining_fraction_idx else NULL
    meta_t_resection_idx <- if (apply_to_meta) t_resection_idx else NULL
    meta_remaining_fraction_idx <- if (apply_to_meta && !complete) remaining_fraction_idx else NULL
  }

  # Apply resection wrapper to target submodels
  if (apply_to_pt) {
    self$pt_growth <- with_resection(
      self$pt_growth,
      t_resection_idx = pt_t_resection_idx,
      complete = complete,
      remaining_fraction_idx = pt_remaining_fraction_idx
    )
  }

  if (apply_to_meta) {
    self$meta_growth <- with_resection(
      self$meta_growth,
      t_resection_idx = meta_t_resection_idx,
      complete = complete,
      remaining_fraction_idx = meta_remaining_fraction_idx
    )
  }

  # Return self for pipe chaining
  return(self)
}


#' Extend Parameters for Resection
#'
#' Internal function to extend a ParameterObject with resection parameters.
#'
#' @param base_params [ParameterObject] Base parameters
#' @param t_resection_idx [integer] Index for t_resection parameter
#' @param complete [logical] Complete resection?
#' @param remaining_fraction_idx [integer] Index for remaining_fraction (partial only)
#'
#' @return [ParameterObject] Extended parameter object
#'
#' @keywords internal
.extend_parameters_for_resection <- function(base_params, t_resection_idx,
                                              complete, remaining_fraction_idx) {
  # Get base parameter info using accessor functions
  base_names <- get_param_names(base_params)
  base_idx <- get_param_idx(base_params)
  base_type <- get_param_type(base_params)
  base_status <- get_param_status(base_params)

  # Convert base bounds from internal format to constructor format
  # Internal: bounds$lower, bounds$upper (named vectors)
  # Constructor: list(param_name = c(lower, upper), ...)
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

  # Determine which new params to add (resection params are fixed, no bounds needed)
  if (complete) {
    new_names <- "t_resection"
    new_idx <- t_resection_idx
    new_type <- PARAM_TYPE_OWNED
    new_status <- PARAM_STATUS_FIXED
  } else {
    new_names <- c("t_resection", "remaining_fraction")
    new_idx <- c(t_resection_idx, remaining_fraction_idx)
    new_type <- c(PARAM_TYPE_OWNED, PARAM_TYPE_OWNED)
    new_status <- c(PARAM_STATUS_FIXED, PARAM_STATUS_FIXED)
  }

  # Combine and create new ParameterObject
  ParameterObject(
    names = c(base_names, new_names),
    idx = c(base_idx, new_idx),
    type = c(base_type, new_type),
    status = c(base_status, new_status),
    bounds = base_bounds
  )
}
