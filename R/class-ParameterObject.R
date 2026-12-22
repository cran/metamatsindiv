#' Parameter Type Constants
#'
#' Constants defining parameter ownership types for use in [ParameterObject].
#'
#' @details
#' - `PARAM_TYPE_OWNED`: This SubModel owns the parameter and controls its optimization
#' - `PARAM_TYPE_SHARED`: This SubModel references another SubModel's parameter (read-only)
#' - `PARAM_TYPES`: Vector of all valid parameter types for validation
#'
#' @seealso [ParameterObject], [param-status-constants]
#'
#' @examples
#' PARAM_TYPES
#'
#' # In the Gompertz model, the metastases share the growth parameters of the primary tumor
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12)
#' get_param_type(get_parameters(get_meta_model(model))) == PARAM_TYPE_SHARED
#'
#' @name param-type-constants
#' @rdname param-type-constants
NULL

#' @rdname param-type-constants
#' @export
PARAM_TYPE_OWNED <- "owned"

#' @rdname param-type-constants
#' @export
PARAM_TYPE_SHARED <- "shared"

#' @rdname param-type-constants
#' @export
PARAM_TYPES <- c(PARAM_TYPE_OWNED, PARAM_TYPE_SHARED)

#' Parameter Status Constants
#'
#' Constants defining parameter optimization status for use in [ParameterObject].
#'
#' @details
#' - `PARAM_STATUS_FIXED`: Parameter is not optimized (constant value)
#' - `PARAM_STATUS_OPTIM`: Parameter is optimized on its natural scale
#' - `PARAM_STATUS_OPTIM_LOG`: Parameter is optimized on log scale (for positive parameters)
#' - `PARAM_STATUS_OPTIM_LOGIT`: Parameter is optimized on logit scale (for bounded parameters)
#' - `PARAM_STATUS_OPTIM_PROBIT`: Parameter is optimized on probit scale (for bounded parameters)
#' - `PARAM_STATUSES`: Vector of all valid parameter statuses for validation
#'
#' @seealso [ParameterObject], [param-type-constants]
#'
#' @examples
#' PARAM_STATUSES
#'
#' # Fix K and optimize alpha on the log scale
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12)
#' model <- set_param_optim(model, pt = c(alpha = PARAM_STATUS_OPTIM_LOG, K = PARAM_STATUS_FIXED))
#' get_param_status(get_parameters(get_pt_model(model)))
#'
#' @name param-status-constants
#' @rdname param-status-constants
NULL

#' @rdname param-status-constants
#' @export
PARAM_STATUS_FIXED <- "fixed"

#' @rdname param-status-constants
#' @export
PARAM_STATUS_OPTIM <- "optim"

#' @rdname param-status-constants
#' @export
PARAM_STATUS_OPTIM_LOG <- "optim.log"

#' @rdname param-status-constants
#' @export
PARAM_STATUS_OPTIM_LOGIT <- "optim.logit"

#' @rdname param-status-constants
#' @export
PARAM_STATUS_OPTIM_PROBIT <- "optim.probit"

#' @rdname param-status-constants
#' @export
PARAM_STATUSES <- c(
  PARAM_STATUS_FIXED,
  PARAM_STATUS_OPTIM,
  PARAM_STATUS_OPTIM_LOG,
  PARAM_STATUS_OPTIM_LOGIT,
  PARAM_STATUS_OPTIM_PROBIT
)

# Reserved suffixes for parameter name sanitization (internal, not exported)
PARAM_NAME_RESERVED_SUFFIXES <- c(".pt", ".meta", ".diss")

#' ParameterObject
#'
#' Creates an Object of class ParameterObject. This class represents the
#' parameters of a submodel.
#'
#' @param names \[character\] Human readable names for the parameters.
#'   Names must not end with reserved suffixes: `.pt`, `.meta`, `.diss`
#'   (these are reserved for automatic name sanitization in ModelObject).
#' @param idx \[integer\] Indexes of the parameters in the model parameter vector
#' @param type \[character, "owned" | "shared"\] Ownership of the parameter:
#'   - `"owned"`: This SubModel owns the parameter and can modify it
#'   - `"shared"`: This SubModel references another SubModel's parameter (read-only)
#' @param status \[character, "fixed" | "optim" | "optim.log" | "optim.logit" | "optim.probit" | NA\] Optimization behavior:
#'   - `"optim"`: Parameter will be optimized on its natural scale
#'   - `"optim.log"`: Parameter will be optimized on log scale
#'   - `"optim.logit"`: Parameter will be optimized on logit scale (requires finite bounds)
#'   - `"optim.probit"`: Parameter will be optimized on probit scale (requires finite bounds)
#'   - `"fixed"`: Parameter is not optimized
#'   - `NA`: Required for shared parameters (optimization handled by owner)
#' @param bounds \[list\] A named list of (lower bound, upper bound) vectors.
#'   The names must correspond to one of the optimizable parameters. The bound
#'   should be provided on the non-transformed parameter scale and parameters
#'   without bound will not be constrained during optimization.
#'
#' @return A newly constructed ParameterObject object
#'
#' @details
#' The `type` argument specifies parameter ownership:
#' - `PARAM_TYPE_OWNED` (`"owned"`): This SubModel owns the parameter. It can
#'   modify the value and control optimization behavior via `status`.
#' - `PARAM_TYPE_SHARED` (`"shared"`): This SubModel references a parameter
#'   owned by another SubModel. The parameter cannot be modified through this
#'   SubModel, and `status` must be `NA` (optimization is handled by the owner).
#'
#' When multiple SubModels reference the same parameter index:
#' - Exactly one SubModel must declare it as `"owned"`
#' - Other SubModels must declare it as `"shared"`
#' - All must use the same parameter name
#'
#' The `status` argument controls optimization behavior (only for owned parameters):
#' - `PARAM_STATUS_OPTIM` (`"optim"`): Optimized on natural scale
#' - `PARAM_STATUS_OPTIM_LOG` (`"optim.log"`): Optimized on log scale (for positive parameters)
#' - `PARAM_STATUS_OPTIM_LOGIT` (`"optim.logit"`): Optimized on logit scale (for bounded parameters)
#' - `PARAM_STATUS_OPTIM_PROBIT` (`"optim.probit"`): Optimized on probit scale (for bounded parameters)
#' - `PARAM_STATUS_FIXED` (`"fixed"`): Not optimized
#'
#' For `optim.logit` and `optim.probit`, finite bounds are required. The parameter is
#' transformed from (a, b) to (-Inf, +Inf) using logit or probit, enabling unconstrained optimization.
#'
#' @seealso [PARAM_TYPE_OWNED], [PARAM_TYPE_SHARED], [PARAM_TYPES],
#'   [PARAM_STATUS_FIXED], [PARAM_STATUS_OPTIM], [PARAM_STATUS_OPTIM_LOG],
#'   [PARAM_STATUS_OPTIM_LOGIT], [PARAM_STATUS_OPTIM_PROBIT], [PARAM_STATUSES]
#'
#' @examples
#' # Create a parameter object with owned parameters
#' params <- ParameterObject(
#'   names = c("alpha", "K"),
#'   idx = c(1, 2),
#'   type = c(PARAM_TYPE_OWNED, PARAM_TYPE_OWNED),
#'   status = c(PARAM_STATUS_OPTIM, PARAM_STATUS_FIXED)
#' )
#' params
#'
#' # Create a parameter object with a shared parameter
#' params_shared <- ParameterObject(
#'   names = c("alpha", "K_meta"),
#'   idx = c(1, 3),
#'   type = c(PARAM_TYPE_SHARED, PARAM_TYPE_OWNED),
#'   status = c(NA, PARAM_STATUS_FIXED)  # shared params must have NA status
#' )
#'
#' # With bounds on optimizable parameters
#' params_bounded <- ParameterObject(
#'   names = c("mu", "gamma"),
#'   idx = c(1, 2),
#'   type = c(PARAM_TYPE_OWNED, PARAM_TYPE_OWNED),
#'   status = c(PARAM_STATUS_OPTIM_LOG, PARAM_STATUS_OPTIM),
#'   bounds = list(mu = c(1e-15, 1e-5), gamma = c(0, 1))
#' )
#'
#' @export
ParameterObject <- function(names, idx, type, status, bounds = list()) {
  .check_arg(names, "character")
  number = length(names)
  if (length(unique(names)) != length(names)) {
    stop_param_duplicate_names(names)
  }

  # Validate reserved suffixes
  reserved_names <- purrr::map_lgl(names, function(n) {
    any(purrr::map_lgl(PARAM_NAME_RESERVED_SUFFIXES, function(suffix) {
      endsWith(n, suffix)
    }))
  })
  if (any(reserved_names)) {
    stop_param_reserved_suffix(
      names[reserved_names],
      PARAM_NAME_RESERVED_SUFFIXES
    )
  }

  .check_arg(idx, "numeric")
  .validate(idx, .validate_length, length = number)
  .validate(idx, .validate_index)
  .check_arg(type, "character")
  .validate(type, .validate_length, length = number)
  .validate(type, .validate_values, values = PARAM_TYPES)

  # Validate status: must be NA for shared, valid status for owned
  for (i in seq_along(type)) {
    if (type[i] == PARAM_TYPE_SHARED) {
      if (!is.na(status[i])) {
        stop_param_shared_status_not_na(names[i])
      }
    } else {
      # owned parameter
      if (is.na(status[i])) {
        stop_param_owned_status_missing(names[i], PARAM_STATUSES)
      }
      if (!status[i] %in% PARAM_STATUSES) {
        stop_param_invalid_status(names[i], status[i], PARAM_STATUSES)
      }
    }
  }

  .check_arg(bounds, "list")
  # Only owned parameters with optim status can have bounds
  owned_optim_names <- names[
    type == PARAM_TYPE_OWNED &
      status %in%
        c(
          PARAM_STATUS_OPTIM,
          PARAM_STATUS_OPTIM_LOG,
          PARAM_STATUS_OPTIM_LOGIT,
          PARAM_STATUS_OPTIM_PROBIT
        )
  ]
  .validate(bounds, function(bounds) {
    if (length(bounds) == 0) {
      return(invisible(TRUE))
    }

    local_names = base::names(bounds)
    wrong_names = local_names[!local_names %in% owned_optim_names]
    if (length(wrong_names) > 0) {
      return(c(
        x = glue(
          "{toString(wrong_names)} do not correspond to optimizable owned parameters"
        ),
        i = glue(
          "Parameters that can have bounds are: {toString(owned_optim_names)}"
        )
      ))
    }

    format = purrr::map_lgl(bounds, function(x) {
      is.numeric(x) & length(x) == 2 & x[1] <= x[2]
    })
    if (!all(format)) {
      return(c(
        x = "Wrong format",
        i = "This argument expects a list of ordered 2 elements numeric vectors"
      ))
    }

    invisible(TRUE)
  })

  optim_names = owned_optim_names

  raw_lb = purrr::map_dbl(bounds, 1)
  lower_bounds = rep_len(NA_real_, number)
  base::names(lower_bounds) <- names
  lower_bounds[optim_names] <- -Inf
  lower_bounds[base::names(bounds)] <- raw_lb[base::names(bounds)]

  raw_ub = purrr::map_dbl(bounds, 2)
  upper_bounds = rep_len(NA_real_, number)
  base::names(upper_bounds) <- names
  upper_bounds[optim_names] <- Inf
  upper_bounds[base::names(bounds)] <- raw_ub[base::names(bounds)]

  # Validate that logit/probit parameters have finite bounds
  transform_statuses <- c(PARAM_STATUS_OPTIM_LOGIT, PARAM_STATUS_OPTIM_PROBIT)
  transform_param_names <- names[
    type == PARAM_TYPE_OWNED & status %in% transform_statuses
  ]
  for (param_name in transform_param_names) {
    lb <- lower_bounds[param_name]
    ub <- upper_bounds[param_name]
    if (is.infinite(lb) || is.infinite(ub)) {
      stop_param_transform_requires_finite_bounds(
        param_name,
        c(lb, ub),
        status[param_name]
      )
    }
  }

  base::names(idx) <- names
  base::names(type) <- names
  base::names(status) <- names

  self <- list(
    names = names,
    number = number,
    idx = idx,
    type = type,
    status = status,
    bounds = list(
      lower = lower_bounds,
      upper = upper_bounds
    )
  )
  class(self) <- "ParameterObject"
  return(self)
}

#' @export
set_param_optim.ParameterObject <- function(self, ...) {
  arg_list <- list(...)
  arg_val <- as.character(arg_list)

  .validate(
    arg_val,
    .validate_values,
    values = c("fixed", "optim", "optim.log", "optim.logit", "optim.probit")
  )
  arg_names <- names(arg_list)

  # ensure that names exists
  if (any(!arg_names %in% self$names)) {
    idx <- !arg_names %in% self$names
    stop_param_name_not_found(
      arg_names[idx],
      self$names,
      "Impossible to set the parameters, incorrect names"
    )
  }

  # ensure only owned parameters can have their optimization status changed
  shared_param <- self$names[self$type == PARAM_TYPE_SHARED]
  optim_statuses <- c(
    PARAM_STATUS_OPTIM,
    PARAM_STATUS_OPTIM_LOG,
    PARAM_STATUS_OPTIM_LOGIT,
    PARAM_STATUS_OPTIM_PROBIT
  )
  optim_param <- arg_names[arg_val %in% optim_statuses]
  both <- intersect(shared_param, optim_param)

  if (length(both) > 0) {
    stop_param_shared_cannot_optimize(both)
  }

  # Validate that logit/probit parameters have finite bounds before changing status
  transform_statuses <- c(PARAM_STATUS_OPTIM_LOGIT, PARAM_STATUS_OPTIM_PROBIT)
  transform_param <- arg_names[arg_val %in% transform_statuses]
  for (param_name in transform_param) {
    lb <- self$bounds$lower[param_name]
    ub <- self$bounds$upper[param_name]
    if (is.na(lb) || is.na(ub) || is.infinite(lb) || is.infinite(ub)) {
      stop_param_transform_requires_finite_bounds(
        param_name,
        c(lb, ub),
        arg_val[arg_names == param_name]
      )
    }
  }

  self$status[arg_names] <- arg_val

  # Ensure that parameters that are not optimized do not have bounds
  fixed_param <- arg_names[arg_val == PARAM_STATUS_FIXED]
  self$bounds$lower[fixed_param] <- NA
  self$bounds$upper[fixed_param] <- NA

  # Ensure that parameters that were previously non optimizable, now have infinite bounds
  optim_param <- self$names[self$status %in% optim_statuses]
  self$bounds$lower[is.na(self$bounds$lower[optim_param])] <- -Inf
  self$bounds$upper[is.na(self$bounds$upper[optim_param])] <- Inf

  return(self)
}


#' @rdname set_param_bounds
#' @export
set_param_bounds.ParameterObject <- function(self, ...) {
  bounds <- list(...)

  arg_names <- names(bounds)
  optim_names <- self$names[
    self$status %in%
      c(
        PARAM_STATUS_OPTIM,
        PARAM_STATUS_OPTIM_LOG,
        PARAM_STATUS_OPTIM_LOGIT,
        PARAM_STATUS_OPTIM_PROBIT
      )
  ]
  # ensure that names exists
  if (any(!arg_names %in% optim_names)) {
    idx <- !arg_names %in% optim_names
    stop_param_bounds_incorrect_name(arg_names[idx], optim_names)
  }

  correct <- purrr::map_lgl(bounds, function(x) {
    is.numeric(x) & length(x) == 2 & x[1] <= x[2]
  })
  if (any(!correct)) {
    stop_param_bounds_format(arg_names[!correct])
  }

  raw_lb = purrr::map_dbl(bounds, 1)
  self$bounds$lower[arg_names] <- raw_lb[arg_names]

  raw_ub = purrr::map_dbl(bounds, 2)
  self$bounds$upper[arg_names] <- raw_ub[arg_names]

  self
}

#' @rdname get_idx_optim
#' @export
get_idx_optim.ParameterObject <- function(self, ...) {
  optim_param <- which(
    self$status %in%
      c(
        PARAM_STATUS_OPTIM,
        PARAM_STATUS_OPTIM_LOG,
        PARAM_STATUS_OPTIM_LOGIT,
        PARAM_STATUS_OPTIM_PROBIT
      )
  )
  self$idx[optim_param]
}

#' @rdname get_idx_optim_log
#' @export
get_idx_optim_log.ParameterObject <- function(self, ...) {
  optim_log_param <- which(self$status == PARAM_STATUS_OPTIM_LOG)
  self$idx[optim_log_param]
}

#' @rdname get_idx_optim_logit
#' @export
get_idx_optim_logit.ParameterObject <- function(self, ...) {
  optim_logit_param <- which(self$status == PARAM_STATUS_OPTIM_LOGIT)
  self$idx[optim_logit_param]
}

#' @rdname get_idx_optim_probit
#' @export
get_idx_optim_probit.ParameterObject <- function(self, ...) {
  optim_probit_param <- which(self$status == PARAM_STATUS_OPTIM_PROBIT)
  self$idx[optim_probit_param]
}


#' @rdname check_parameters_inbounds
#'
#' @export
check_parameters_inbounds.ParameterObject <- function(self, values, ...) {
  .check_arg(values, "numeric")
  .validate(values, function(v) {
    if (length(v) < max(self$idx)) {
      return(c(
        glue(
          x = "Incorrect values vector",
          i = "Needs at least {max(self$idx)} values"
        )
      ))
    }
    invisible(TRUE)
  })

  correct <- purrr::imap_lgl(self$idx, function(idx, name) {
    values[idx] >= self$bounds$lower[name] &
      values[idx] <= self$bounds$upper[name]
  })

  incorrect = which(!correct)
  if (length(incorrect) > 0) {
    stop_param_out_of_bounds(
      param_names = self$names[incorrect],
      values = values[self$idx[incorrect]],
      lower = self$bounds$lower[incorrect],
      upper = self$bounds$upper[incorrect]
    )
  }
}

#' @export
as.character.ParameterObject <- function(x, ...) {
  optim_statuses <- c(
    PARAM_STATUS_OPTIM,
    PARAM_STATUS_OPTIM_LOG,
    PARAM_STATUS_OPTIM_LOGIT,
    PARAM_STATUS_OPTIM_PROBIT
  )
  purrr::imap_chr(x$names, function(param, i) {
    if (x$type[i] == PARAM_TYPE_SHARED) {
      glue("{param} (shared)")
    } else if (x$status[i] %in% optim_statuses) {
      glue(
        "{param} ({x$status[i]}, [{x$bounds$lower[i]} - {x$bounds$upper[i]}])"
      )
    } else {
      glue("{param} ({x$status[i]})")
    }
  })
}

#' @export
toString.ParameterObject <- function(x, ...) {
  toString(as.character(x))
}

#' @export
print.ParameterObject <- function(x, ...) {
  cat(toString(x))
  cat("\n")
  invisible(x)
}

#' @rdname get_param_bounds
#' @export
get_param_bounds.ParameterObject <- function(
  self,
  optim_transform = FALSE,
  ...
) {
  .check_arg(optim_transform, "logical")
  .validate(optim_transform, .validate_length)

  optim_statuses <- c(
    PARAM_STATUS_OPTIM,
    PARAM_STATUS_OPTIM_LOG,
    PARAM_STATUS_OPTIM_LOGIT,
    PARAM_STATUS_OPTIM_PROBIT
  )
  optim_param_idx <- which(self$status %in% optim_statuses)
  optim_param <- self$names[optim_param_idx]

  lb = self$bounds$lower[optim_param]
  ub = self$bounds$upper[optim_param]

  if (optim_transform) {
    # Log-scale params: transform bounds to log scale
    log_param_idx <- which(self$status == PARAM_STATUS_OPTIM_LOG)
    log_param <- self$names[log_param_idx]
    lb[log_param] <- log(lb[log_param])
    ub[log_param] <- log(ub[log_param])

    # Logit/probit params: optimizer works in unbounded space
    transform_statuses <- c(PARAM_STATUS_OPTIM_LOGIT, PARAM_STATUS_OPTIM_PROBIT)
    transform_param_idx <- which(self$status %in% transform_statuses)
    transform_param <- self$names[transform_param_idx]
    lb[transform_param] <- -Inf
    ub[transform_param] <- Inf
  }

  list(
    lower = lb,
    upper = ub,
    idx = get_idx_optim(self)
  )
}

#' @rdname get_parameters
#' @export
get_parameters.ParameterObject <- function(self, type = PARAM_TYPES, ...) {
  .check_arg(type, "character")
  .validate(type, .validate_values, values = PARAM_TYPES)

  idx <- which(self$type %in% type)

  self$names[idx]
}

#' @export
get_param_idx.ParameterObject <- function(self) {
  self$idx
}

#' @export
get_param_names.ParameterObject <- function(self, ...) {
  self$names
}

#' @export
get_param_type.ParameterObject <- function(self) {
  self$type
}

#' @export
get_param_status.ParameterObject <- function(self) {
  self$status
}

# --- Transform utility functions (internal) ---

#' Logit transform with custom bounds
#'
#' Maps a value from (a, b) to (-Inf, +Inf) using logit transformation.
#'
#' @param x Value in (a, b)
#' @param a Lower bound
#' @param b Upper bound
#' @return Value in (-Inf, +Inf)
#' @keywords internal
.logit_transform <- function(x, a, b) {
  u <- (x - a) / (b - a)
  log(u / (1 - u))
}

#' Inverse logit transform with custom bounds
#'
#' Maps a value from (-Inf, +Inf) to (a, b) using inverse logit transformation.
#'
#' @param y Value in (-Inf, +Inf)
#' @param a Lower bound
#' @param b Upper bound
#' @return Value in (a, b)
#' @keywords internal
.inv_logit_transform <- function(y, a, b) {
  u <- 1 / (1 + exp(-y))
  a + u * (b - a)
}

#' Probit transform with custom bounds
#'
#' Maps a value from (a, b) to (-Inf, +Inf) using probit transformation.
#'
#' @param x Value in (a, b)
#' @param a Lower bound
#' @param b Upper bound
#' @return Value in (-Inf, +Inf)
#' @keywords internal
.probit_transform <- function(x, a, b) {
  u <- (x - a) / (b - a)
  stats::qnorm(u)
}

#' Inverse probit transform with custom bounds
#'
#' Maps a value from (-Inf, +Inf) to (a, b) using inverse probit transformation.
#'
#' @param y Value in (-Inf, +Inf)
#' @param a Lower bound
#' @param b Upper bound
#' @return Value in (a, b)
#' @keywords internal
.inv_probit_transform <- function(y, a, b) {
  u <- stats::pnorm(y)
  a + u * (b - a)
}
