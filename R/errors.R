# ==============================================================================
# ERROR FUNCTIONS FOR METAMATS
# ==============================================================================
#
# This file contains all error functions for the metamatsindiv package.
# All errors use cli::cli_abort() for consistent formatting.
#
# Error class hierarchy:
#   err_metamats (base)
#   ├── err_arg (argument errors)
#   ├── err_param (parameter errors)
#   ├── err_model (model construction errors)
#   ├── err_data (data errors)
#   ├── err_api (API usage errors)
#   ├── err_fit (fitting errors)
#   └── err_domain (domain-specific errors)
#
# ==============================================================================


# ==============================================================================
# ARGUMENT ERRORS (err_arg)
# ==============================================================================

#' Stop with invalid argument type error
#' @keywords internal
stop_invalid_arg <- function(arg, arg_name, type, call) {
  cli::cli_abort(
    message = c(
      "Invalid argument type",
      x = "Expected class \"{type}\" for argument `{arg_name}` but:
        \t class({arg_name}) = \"{toString(class(arg))}\""
    ),
    class = c("err_invalid_arg", "err_arg", "err_metamats"),
    call = call
  )
}

#' Stop with validation error
#' @keywords internal
stop_validation <- function(arg, arg_name, message, call) {
  if (is.null(names(message)))
    names(message) = "!"
  if(names(message)[1] == "")
    names(message)[1] = "!"

  cli::cli_abort(
    message =  c(
      "Validation failed for argument `{arg_name}`",
      message
    ),
    class = c("err_validation", "err_arg", "err_metamats"),
    call = call
  )
}


# ==============================================================================
# PARAMETER ERRORS (err_param)
# ==============================================================================

#' Stop with duplicate parameter names error
#' @keywords internal
stop_param_duplicate_names <- function(names, call = sys.call(-1)) {
  dup_names <- names[duplicated(names)]
  cli::cli_abort(
    message = c(
      "Failed to create ParameterObject",
      x = "Duplicate parameter names: {toString(unique(dup_names))}"
    ),
    class = c("err_param_duplicate_names", "err_param", "err_metamats"),
    call = call
  )
}

#' Stop with reserved suffix error
#' @keywords internal
stop_param_reserved_suffix <- function(invalid_names, reserved_suffixes, call = sys.call(-1)) {
  cli::cli_abort(
    message = c(
      "Failed to create ParameterObject",
      x = "Parameter names cannot end with reserved suffixes: {toString(reserved_suffixes)}",
      i = "Invalid names: {toString(invalid_names)}"
    ),
    class = c("err_param_reserved_suffix", "err_param", "err_metamats"),
    call = call
  )
}

#' Stop when shared parameter has non-NA status
#' @keywords internal
stop_param_shared_status_not_na <- function(param_name, call = sys.call(-1)) {
  cli::cli_abort(
    message = c(
      "Failed to create ParameterObject",
      x = "Shared parameter '{param_name}' must have status = NA",
      i = "Optimization is controlled by the owning SubModel"
    ),
    class = c("err_param_shared_status", "err_param", "err_metamats"),
    call = call
  )
}

#' Stop when owned parameter is missing status
#' @keywords internal
stop_param_owned_status_missing <- function(param_name, valid_statuses, call = sys.call(-1)) {
  cli::cli_abort(
    message = c(
      "Failed to create ParameterObject",
      x = "Owned parameter '{param_name}' must have a valid status",
      i = "Valid statuses: {toString(valid_statuses)}"
    ),
    class = c("err_param_owned_status", "err_param", "err_metamats"),
    call = call
  )
}

#' Stop when parameter has invalid status
#' @keywords internal
stop_param_invalid_status <- function(param_name, invalid_status, valid_statuses, call = sys.call(-1)) {
  cli::cli_abort(
    message = c(
      "Failed to create ParameterObject",
      x = "Invalid status '{invalid_status}' for parameter '{param_name}'",
      i = "Valid statuses: {toString(valid_statuses)}"
    ),
    class = c("err_param_invalid_status", "err_param", "err_metamats"),
    call = call
  )
}

#' Stop when parameter name is not found
#' @keywords internal
stop_param_name_not_found <- function(missing_names, available_names, context = NULL, call = sys.call(-1)) {
  header <- if (is.null(context)) {
    "Parameter not found"
  } else {
    context
  }

  msg_x <- paste0("No parameter named `", missing_names, "`")
  names(msg_x) <- rep("x", length(msg_x))

  cli::cli_abort(
    message = c(
      header,
      msg_x,
      i = "Available parameters: {toString(available_names)}"
    ),
    class = c("err_param_not_found", "err_param", "err_metamats"),
    call = call
  )
}

#' Stop when trying to optimize shared parameter
#' @keywords internal
stop_param_shared_cannot_optimize <- function(shared_params, call = sys.call(-1)) {
  msg_x <- paste0("Parameter `", shared_params, "` is shared and cannot be optimized")
  names(msg_x) <- rep("x", length(msg_x))

  cli::cli_abort(
    message = c(
      "Failed to change the parameters to be optimized",
      msg_x,
      i = "Optimization is controlled by the owning SubModel"
    ),
    class = c("err_param_shared_optim", "err_param", "err_metamats"),
    call = call
  )
}

#' Stop when bounds are set for non-optimizable parameter
#' @keywords internal
stop_param_bounds_incorrect_name <- function(missing_names, optimizable_names, call = sys.call(-1)) {
  msg_x <- paste0("No optimizable parameter named `", missing_names, "`")
  names(msg_x) <- rep("x", length(msg_x))

  cli::cli_abort(
    message = c(
      "Impossible to set new bounds for the parameters, incorrect names",
      msg_x,
      i = "Optimizable parameters: {toString(optimizable_names)}"
    ),
    class = c("err_param_bounds", "err_param", "err_metamats"),
    call = call
  )
}

#' Stop when bounds have wrong format
#' @keywords internal
stop_param_bounds_format <- function(invalid_names, call = sys.call(-1)) {
  msg_x <- paste0("Wrong bound format (expected (min, max) vector) `", invalid_names, "`")
  names(msg_x) <- rep("x", length(msg_x))

  cli::cli_abort(
    message = c(
      "Impossible to set new bounds for the parameters",
      msg_x,
      i = "Each bound should be a numeric vector of length 2 with lower <= upper"
    ),
    class = c("err_param_bounds", "err_param", "err_metamats"),
    call = call
  )
}

#' Stop when parameter values are out of bounds
#' @keywords internal
stop_param_out_of_bounds <- function(param_names, values, lower, upper, call = sys.call(-1)) {
  msg <- character(2 * length(param_names))
  msg_x <- paste0("Parameter `", param_names, "` is not in bounds")
  msg_i <- paste0(param_names, " = ", values, " (bounds: ", lower, " - ", upper, ")")
  msg[seq(1, 2 * length(param_names) - 1, 2)] <- msg_x
  msg[seq(2, 2 * length(param_names), 2)] <- msg_i
  names(msg) <- rep(c("x", "i"), length(param_names))

  cli::cli_abort(
    message = c(
      "Parameters out of bounds",
      msg
    ),
    class = c("err_param_out_of_bounds", "err_param", "err_metamats"),
    call = call
  )
}

#' Stop when multiple bounds are defined for same parameter index
#' @keywords internal
stop_param_multiple_bounds <- function(duplicate_indices, call = sys.call(-1)) {
  cli::cli_abort(
    message = c(
      "Impossible to get the bounds for the parameters of the model",
      x = "Several bounds are defined for parameter at index {toString(duplicate_indices)}"
    ),
    class = c("err_param_multiple_bounds", "err_param", "err_metamats"),
    call = call
  )
}

#' Stop with parameter ownership validation errors
#' @keywords internal
stop_param_ownership_invalid <- function(errors, call = sys.call(-1)) {
  names(errors) <- rep("x", length(errors))
  cli::cli_abort(
    message = c(
      "Invalid parameter ownership configuration",
      errors
    ),
    class = c("err_param_ownership", "err_param", "err_metamats"),
    call = call
  )
}

#' Stop when transform parameter has non-finite bounds
#' @keywords internal
stop_param_transform_requires_finite_bounds <- function(param_name, bounds, status, call = sys.call(-1)) {
  cli::cli_abort(
    message = c(
      "Invalid bounds for transformed parameter",
      x = "Parameter '{param_name}' with status '{status}' has non-finite bounds: [{bounds[1]}, {bounds[2]}]",
      i = "Logit and probit transforms require finite bounds (a, b) where a < b"
    ),
    class = c("err_param_transform_bounds", "err_param", "err_metamats"),
    call = call
  )
}


# ==============================================================================
# MODEL ERRORS (err_model)
# ==============================================================================

#' Stop when parameter index exceeds model parameter vector
#' @keywords internal
stop_model_param_index_mismatch <- function(submodel_type, n_param, max_idx, call = sys.call(-1)) {
  cli::cli_abort(
    message = c(
      "Mismatch between model parameter vector and {submodel_type} parameters indexes",
      i = "The model has {n_param} parameters",
      x = "The maximum index is {max_idx}"
    ),
    class = c("err_model_param_index", "err_model", "err_metamats"),
    call = call
  )
}

#' Stop when function receives incompatible parameter count
#' @keywords internal
stop_model_incompatible_param_count <- function(expected, actual, context = NULL, call = sys.call(-1)) {
  header <- if (is.null(context)) {
    "Incompatible parameters for the given function"
  } else {
    paste0("Incompatible parameters for the ", context)
  }

  cli::cli_abort(
    message = c(
      header,
      i = "Expected {expected} parameters",
      x = "Received {actual} parameters"
    ),
    class = c("err_model_incompatible_param", "err_model", "err_metamats"),
    call = call
  )
}

#' Stop when non-ODE model has extra_args
#' @keywords internal
stop_model_direct_extra_args <- function(call = sys.call(-1)) {
  cli::cli_abort(
    message = c(
      "Direct (non-ODE) growth models cannot have extra parameters",
      i = "Set ode = TRUE to use extra_args, or remove extra_args"
    ),
    class = c("err_model_direct_extra_args", "err_model", "err_metamats"),
    call = call
  )
}

#' Stop when model type is incompatible
#' @keywords internal
stop_model_incompatible_type <- function(expected_type, actual_type, context = NULL, call = sys.call(-1)) {
  header <- if (is.null(context)) {
    "Incompatible model"
  } else {
    paste0("Incompatible ", context)
  }

  cli::cli_abort(
    message = c(
      header,
      i = "Expected: {expected_type}",
      x = "Received: {actual_type}"
    ),
    class = c("err_model_incompatible_type", "err_model", "err_metamats"),
    call = call
  )
}


# ==============================================================================
# DATA ERRORS (err_data)
# ==============================================================================

#' Stop when primary tumor data at diagnosis is missing or multiple
#' @keywords internal
stop_data_missing_pt_diag <- function(n_rows, call = sys.call(-1)) {
  if (n_rows == 0) {
    msg <- "No measurement found for PT (tumor_id = 0) at diagnosis (time = 0)"
  } else {
    msg <- "Multiple measurements found for PT at diagnosis ({n_rows} rows)"
  }

  cli::cli_abort(
    message = c(
      "Invalid tumor data: primary tumor at diagnosis",
      x = msg,
      i = "There must be exactly one row with tumor_id = 0 and time = 0"
    ),
    class = c("err_data_missing_pt", "err_data", "err_metamats"),
    call = call
  )
}

#' Stop when metastasis data is missing
#' @keywords internal
stop_data_missing_meta <- function(call = sys.call(-1)) {
  cli::cli_abort(
    message = c(
      "Invalid tumor data: no metastasis measurements",
      x = "There must be at least one row with tumor_id > 0"
    ),
    class = c("err_data_missing_meta", "err_data", "err_metamats"),
    call = call
  )
}

#' Stop when required data argument is missing
#' @keywords internal
stop_data_missing_arg <- function(arg_names, call = sys.call(-1)) {
  cli::cli_abort(
    message = c(
      "Missing required data",
      x = "At least one of {toString(paste0('`', arg_names, '`'))} must be specified"
    ),
    class = c("err_data_missing_arg", "err_data", "err_metamats"),
    call = call
  )
}

#' Stop when requested time is not found in data
#' @keywords internal
stop_data_time_not_found <- function(requested_time, available_times = NULL, call = sys.call(-1)) {
  msg <- c(
    "Requested time not found in data",
    x = "No data available at time {requested_time}"
  )

  if (!is.null(available_times)) {
    msg <- c(msg, i = "Available times: {toString(available_times)}")
  }

  cli::cli_abort(
    message = msg,
    class = c("err_data_time_not_found", "err_data", "err_metamats"),
    call = call
  )
}

#' Stop when size at diagnosis cannot be determined
#' @keywords internal
stop_data_size_diag_error <- function(call = sys.call(-1)) {
  cli::cli_abort(
    message = c(
      "Error while getting the size of the primary tumor at diagnosis",
      i = "Check that tumor data contains exactly one row for tumor_id = 0, time = 0"
    ),
    class = c("err_data_size_diag", "err_data", "err_metamats"),
    call = call
  )
}


# ==============================================================================
# API ERRORS (err_api)
# ==============================================================================

#' Stop when no submodel argument is provided
#' @keywords internal
stop_api_missing_submodel_arg <- function(call = sys.call(-1)) {
  cli::cli_abort(
    message = c(
      "Missing submodel argument",
      x = "At least one of `pt`, `meta`, or `dissemination` must be provided"
    ),
    class = c("err_api_missing_arg", "err_api", "err_metamats"),
    call = call
  )
}

#' Stop when parameter is not modifiable
#' @keywords internal
stop_api_param_not_modifiable <- function(invalid_params, submodel_type, valid_params, call = sys.call(-1)) {
  msg_x <- paste0("`", invalid_params, "` is not a modifiable parameter of the ", submodel_type, " growth")
  names(msg_x) <- rep("x", length(msg_x))

  cli::cli_abort(
    message = c(
      "Cannot modify parameter",
      msg_x,
      i = "Modifiable parameters: {toString(valid_params)}"
    ),
    class = c("err_api_param_not_modifiable", "err_api", "err_metamats"),
    call = call
  )
}


# ==============================================================================
# FIT ERRORS (err_fit)
# ==============================================================================

#' Stop when time is ambiguous for fitting
#' @keywords internal
stop_fit_ambiguous_time <- function(n_times, call = sys.call(-1)) {
  cli::cli_abort(
    message = c(
      "Ambiguous time for fitting",
      x = "If time is not specified, only one metastatic event time must be present in data",
      i = "Found {n_times} different times"
    ),
    class = c("err_fit_ambiguous_time", "err_fit", "err_metamats"),
    call = call
  )
}

#' Stop when a log-scale parameter has a negative bound
#' @keywords internal
stop_fit_log_param_bounds <- function(param_names, lower, upper, call = sys.call(-1)) {
  cli::cli_abort(
    message = c(
      "Invalid bounds for a parameter optimised on the log scale",
      x = "{.val {param_names}} {?is/are} optimised with status {.val optim.log}, which needs bounds >= 0, but {?has/have} bounds {.val {paste0('[', lower, ', ', upper, ']')}}",
      i = "The default bounds are [-Inf, Inf]. Set them with {.fn set_param_bounds} before fitting, e.g. {.code set_param_bounds(model, dissemination = list(mu = c(1e-12, 1e-6)))}",
      i = "Finite bounds on every optimised parameter are recommended (and required for {.code n_starts > 1})"
    ),
    class = c("err_fit_log_param_bounds", "err_fit", "err_metamats"),
    call = call
  )
}

#' Stop when no observed lesion is visible at the fitted time
#' @keywords internal
stop_fit_no_visible_lesion <- function(time, min_visible_size, call = sys.call(-1)) {
  cli::cli_abort(
    message = c(
      "No observed lesion to fit",
      x = "No observed metastasis at time {time} is at least {.arg min_visible_size} = {signif(min_visible_size, 3)} cells",
      i = "The Wasserstein criterion compares size distributions, which needs at least one observed lesion; {.fn fit_csd_fixed_t} accepts an empty observation"
    ),
    class = c("err_fit_no_visible_lesion", "err_fit", "err_metamats"),
    call = call
  )
}


# ==============================================================================
# SYSTEM ERRORS (err_sys)
# ==============================================================================

#' Stop for unimplemented functionality
#' @keywords internal
stop_unimplemented <- function(feature, call = sys.call(-1)) {
  cli::cli_abort(
    message = c(
      "Functionality not implemented",
      x = "{feature} is not yet implemented"
    ),
    class = c("err_unimplemented", "err_sys", "err_metamats"),
    call = call
  )
}

#' Stop when function cannot be found
#' @keywords internal
stop_invalid_function <- function(name, package, type, call = sys.call(-1)) {
  pkg_msg <- ""
  if (package != "") pkg_msg <- " in package: `{package}`"
  cli::cli_abort(
    message = c(
      paste0("Impossible to find a `{type}` function named {name}", pkg_msg)
    ),
    class = c("err_invalid_function", "err_sys", "err_metamats"),
    call = call
  )
}


# ==============================================================================
# DOMAIN ERRORS (err_domain)
# ==============================================================================

#' Stop when size at diagnosis is too big for doubling time calculation
#' @keywords internal
stop_size_too_big_for_doubling_time <- function(size_diag, K, calling_function = sys.call(-1)) {
  info_msg <- c(
    i = "carrying capacity K = {K}",
    i = "S = {size_diag}",
    x = "2 * S = {2 * size_diag}"
  )
  if (size_diag >= K)
    names(info_msg)[2] <- "x"

  cli::cli_abort(
    message = c(
      "The size at diagnosis cannot be used to determine alpha",
      info_msg
    ),
    class = c("err_size_too_big_for_doubling_time", "err_domain", "err_metamats"),
    call = calling_function
  )
}

#' Stop when the model predicts more metastases than the caller allows
#' @keywords internal
stop_too_many_births <- function(n_births, max_births, call = sys.call(-1)) {
  cli::cli_abort(
    message = c(
      "Too many metastases to list their birth times",
      x = "The model predicts {format(n_births, big.mark = ',')} metastases, above `max_births` = {format(max_births, big.mark = ',')}",
      i = "Check the dissemination parameters, or raise `max_births`"
    ),
    class = c("err_too_many_births", "err_domain", "err_metamats"),
    n_births = n_births,
    max_births = max_births,
    call = call
  )
}
