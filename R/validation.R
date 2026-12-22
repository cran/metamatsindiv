#' Check argument type
#'
#' @param arg \[any\] Argument to check
#' @param type \[character\] List of classes to match
#' @param null \[logical\] Is the null value allowed?
#'
#' @return Invisibly TRUE if argument is valid, quits with an error otherwise
#' @keywords internal
#'
#' @importFrom methods is
.check_arg <- function(arg, type, null = FALSE) {
    calling_function <- sys.call(-1)
    arg_name <- rlang::as_name(rlang::ensym(arg))

    if (!all(sapply(type, is, object = arg)) && !(is.null(arg) && null)){
        stop_invalid_arg(arg, arg_name, type, calling_function)
    }
    invisible(TRUE)
}

#' Validate argument
#'
#' Ensure that a function argument matches the given condition.
#'
#' @param arg \[any\] Argument to be validated
#' @param .f \[function\] Validation function that takes the argument, returns
#'   TRUE if valid and an error message otherwise
#' @param ... Additional arguments passed onto the validation function
#' @param calling_function \[call\] Calling function context for traceback report
#'
#' @return Invisibly TRUE if argument is valid, quits with an error otherwise
#' @keywords internal
.validate <- function(arg, .f, ..., calling_function = sys.call(-1)) {
    arg_name <- rlang::as_name(rlang::ensym(arg))
    if (is.null(arg)) {return (invisible(NULL))}
    validation_result <- .f(arg, ...)

    if(!isTRUE(validation_result)){
        stop_validation(arg, arg_name, validation_result, calling_function)
    }
    invisible(TRUE)
}

#' Validate length
#'
#' Ensure that the argument has a specified length.
#'
#' @param x \[any\] Argument value
#' @param length \[integer\] Expected length
#' @param empty \[logical\] Is an empty argument valid?
#'
#' @return Invisibly TRUE if argument is valid, quits with an error otherwise
#' @keywords internal
.validate_length <- function(x, length = 1, empty = FALSE) {
    if ((length(x) != length) & !(empty && (length(x) == 0))) {
        return (c(x = glue("Expected length {length} but argument is of length {length(x)}")))
    }
    invisible(TRUE)
}

#' Validate values
#'
#' Ensure that the argument value is one of several options.
#'
#' @param x \[any\] Argument value
#' @param values \[vector\] Allowed values
#'
#' @return Invisibly TRUE if argument is valid, quits with an error otherwise
#' @keywords internal
.validate_values <- function(x, values) {
    if (!all(x %in% values)) {
        return (c(
          x = glue("Must be one of: {toString(values)}"),
          i = glue("Argument value: {toString(x)}")
        ))
    }
    invisible(TRUE)
}

#' Validate indexes
#'
#' Ensure that the argument is a correct index vector.
#'
#' @param x \[any\] Argument value
#'
#' @return Invisibly TRUE if argument is valid, quits with an error otherwise
#' @keywords internal
.validate_index <- function(x) {
  message <- c(x = "Must be a valid index vector")
  details_msg <- character(0)
  if(all(!as.integer(x) == x)) {
    details_msg <- c(details_msg, i = "Indexes Must be integers")
  }

  if(min(x, na.rm = TRUE) < 1){
    details_msg <- c(details_msg, i = "Indexes must be >= 1")
  }

  if (length(details_msg) > 0) {
    return(c(message, details_msg))
  }
  invisible(TRUE)
}

#' Validate parameter ownership model
#'
#' Validates that parameter ownership rules are respected across submodels:
#' - Single owner: Each referenced index has exactly one "owned" declaration
#' - Name consistency: All parameters with the same index must have the same name
#' - Coverage warning: All indices should have an owner
#'
#' @param pt_params [ParameterObject] Primary tumor parameters
#' @param meta_params [ParameterObject] Metastasis parameters
#' @param diss_params [ParameterObject] Dissemination parameters
#' @param n_param \[integer\] Total number of parameters
#'
#' @return Invisibly TRUE if valid, aborts with error otherwise
#' @keywords internal
.validate_parameter_ownership <- function(pt_params, meta_params, diss_params, n_param) {
  # Collect all parameter info from all submodels
  all_params <- list(
    pt = list(params = pt_params, suffix = ".pt"),
    meta = list(params = meta_params, suffix = ".meta"),
    diss = list(params = diss_params, suffix = ".diss")
  )

  # Build index -> ownership map
  ownership_map <- list()
  for (submodel_name in names(all_params)) {
    params <- all_params[[submodel_name]]$params
    for (i in seq_along(params$names)) {
      param_name <- params$names[i]
      param_idx <- params$idx[i]
      param_type <- params$type[i]

      idx_key <- as.character(param_idx)

      if (is.null(ownership_map[[idx_key]])) {
        ownership_map[[idx_key]] <- list()
      }

      ownership_map[[idx_key]] <- append(ownership_map[[idx_key]], list(list(
        name = param_name,
        type = param_type,
        submodel = submodel_name
      )))
    }
  }

  # Validate rules for each index
  errors <- character(0)

  for (idx_key in names(ownership_map)) {
    declarations <- ownership_map[[idx_key]]
    idx <- as.integer(idx_key)

    # Count owners
    owners <- purrr::keep(declarations, ~ .x$type == PARAM_TYPE_OWNED)
    sharers <- purrr::keep(declarations, ~ .x$type == PARAM_TYPE_SHARED)

    # Rule 1: Single owner
    if (length(owners) == 0) {
      errors <- c(errors, glue("x" = "Parameter index {idx} has no owner"))
    } else if (length(owners) > 1) {
      owner_info <- paste(
        purrr::map_chr(owners, ~ glue("{.x$name} in {.x$submodel}")),
        collapse = ", "
      )
      errors <- c(errors, glue("x" = "Parameter index {idx} has multiple owners: {owner_info}"))
    }

    # Rule 2: Name consistency (all declarations for same index must have same name)
    all_names <- unique(purrr::map_chr(declarations, ~ .x$name))
    if (length(all_names) > 1) {
      name_info <- paste(
        purrr::map_chr(declarations, ~ glue("{.x$name} ({.x$submodel})")),
        collapse = ", "
      )
      errors <- c(errors, glue("x" = "Parameter index {idx} has inconsistent names: {name_info}"))
    }
  }

  # Rule 3: Coverage warning (all indices should have an owner)
  declared_indices <- as.integer(names(ownership_map))
  missing_indices <- setdiff(seq_len(n_param), declared_indices)
  if (length(missing_indices) > 0) {
    cli::cli_warn(c(
      "Some parameter indices have no declaration",
      i = "Undeclared indices: {toString(missing_indices)}",
      i = "This may indicate unused parameters in the model"
    ))
  }

  if (length(errors) > 0) {
    stop_param_ownership_invalid(errors)
  }

  invisible(TRUE)
}

.validate_tumor_data <- function(x){

  message <- c(x = "Invalid tumor data")
  message_info <- character()

  expected_cols <- c("tumor_id", "time", "value")
  idx <- !expected_cols %in% colnames(x)

  if(any(idx)) {
    message_info <- c(
      message_info,
      glue("Column `{expected_cols[idx]}` must be present")
    )
  }

  present_cols <- intersect(colnames(x), c("dim", expected_cols))
  idx_types <- !purrr::map_lgl(x[, present_cols, drop = FALSE], is.numeric)
  if(any(idx_types)) {
    message_info <- c(
      message_info,
      glue("Column `{present_cols[idx_types]}` must be numeric")
    )
  }

  if (length(message_info) > 0) {
    names(message_info) <- rep.int("i", length(message_info))
    return(c(message, message_info))
  }
  return(TRUE)
}

#' Sanitize parameter names to ensure uniqueness
#'
#' When owned parameters have duplicate names across submodels, this function
#' renames them with suffix (`.pt`, `.meta`, `.diss`) to ensure uniqueness.
#' Shared parameters are NOT renamed as they reference the same underlying parameter.
#'
#' @param pt_growth [GrowthPT] Primary tumor growth submodel
#' @param meta_growth [GrowthMeta] Metastasis growth submodel
#' @param dissemination [DissFunction] Dissemination submodel
#'
#' @return \[list\] List with sanitized submodels (pt_growth, meta_growth, dissemination)
#' @keywords internal
.sanitize_parameter_names <- function(pt_growth, meta_growth, dissemination) {
  pt_params <- pt_growth$parameters
  meta_params <- meta_growth$parameters
  diss_params <- dissemination$parameters

  # Collect all owned parameter names by submodel
  pt_owned <- pt_params$names[pt_params$type == PARAM_TYPE_OWNED]
  meta_owned <- meta_params$names[meta_params$type == PARAM_TYPE_OWNED]
  diss_owned <- diss_params$names[diss_params$type == PARAM_TYPE_OWNED]

  # Find duplicates among owned parameters only (shared params are fine)
  all_owned <- c(pt_owned, meta_owned, diss_owned)
  dup_names <- unique(all_owned[duplicated(all_owned)])

  if (length(dup_names) == 0) {
    # No duplicates, return unchanged
    return(list(
      pt_growth = pt_growth,
      meta_growth = meta_growth,
      dissemination = dissemination
    ))
  }

  # Warn about conflicts
  cli::cli_warn(c(
    "Duplicate owned parameter names detected across submodels",
    i = "Conflicting names: {toString(dup_names)}",
    i = "Automatically renaming with suffixes: .pt, .meta, .diss"
  ))

  # Rename owned parameters with conflicts
  for (dup_name in dup_names) {
    # Rename in PT if owned
    if (dup_name %in% pt_owned) {
      idx <- which(pt_params$names == dup_name)
      new_name <- paste0(dup_name, ".pt")
      pt_params$names[idx] <- new_name
      names(pt_params$idx)[idx] <- new_name
      names(pt_params$type)[idx] <- new_name
      names(pt_params$status)[idx] <- new_name
      names(pt_params$bounds$lower)[idx] <- new_name
      names(pt_params$bounds$upper)[idx] <- new_name
    }

    # Rename in meta if owned
    if (dup_name %in% meta_owned) {
      idx <- which(meta_params$names == dup_name)
      new_name <- paste0(dup_name, ".meta")
      meta_params$names[idx] <- new_name
      names(meta_params$idx)[idx] <- new_name
      names(meta_params$type)[idx] <- new_name
      names(meta_params$status)[idx] <- new_name
      names(meta_params$bounds$lower)[idx] <- new_name
      names(meta_params$bounds$upper)[idx] <- new_name
    }

    # Rename in diss if owned
    if (dup_name %in% diss_owned) {
      idx <- which(diss_params$names == dup_name)
      new_name <- paste0(dup_name, ".diss")
      diss_params$names[idx] <- new_name
      names(diss_params$idx)[idx] <- new_name
      names(diss_params$type)[idx] <- new_name
      names(diss_params$status)[idx] <- new_name
      names(diss_params$bounds$lower)[idx] <- new_name
      names(diss_params$bounds$upper)[idx] <- new_name
    }
  }

  # Update submodels with renamed parameters
  pt_growth$parameters <- pt_params
  meta_growth$parameters <- meta_params
  dissemination$parameters <- diss_params

  return(list(
    pt_growth = pt_growth,
    meta_growth = meta_growth,
    dissemination = dissemination
  ))
}