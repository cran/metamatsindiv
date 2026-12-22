#' Convert ModelObject to string representation
#'
#' Creates a human-readable string representation of a ModelObject, including
#' submodel names, parameter values, and data summary.
#'
#' @param x [ModelObject] The model object to convert
#' @param ... Additional arguments (ignored)
#'
#' @return [character] A string representation of the model
#'
#' @seealso [print.ModelObject()], [summary.ModelObject()]
#'
#' @examples
#' data <- DataIndiv(tumor_data = tibble::tibble(
#'   tumor_id = c(0, 1, 2),
#'   time = c(0, 365, 365),
#'   value = diam2cell(c(15, 5, 8))
#' ))
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12, data = data)
#' toString(model)
#'
#' @export
toString.ModelObject <- function(x, ...) {
  # Helper to format parameters with consistent scientific notation
  format_params <- function(params, values) {
    formatted_vals <- format(values[params$idx], scientific = TRUE, digits = 4)
    paste0(as.character(params), " = ", formatted_vals, collapse = "\n\t")
  }

  param_pt <- format_params(x$pt_growth$parameters, x$parameters_value)
  param_meta <- format_params(x$meta_growth$parameters, x$parameters_value)
  param_diss <- format_params(x$dissemination$parameters, x$parameters_value)

  # Build data summary line
  data_line <- ""
  if (!is.null(x$data) && nrow(x$data$tumor_data) > 0) {
    n_pt <- sum(x$data$tumor_data$tumor_id == 0)
    n_meta <- sum(x$data$tumor_data$tumor_id != 0)
    n_unique <- length(unique(x$data$tumor_data$tumor_id[x$data$tumor_data$tumor_id != 0]))
    # .trim = FALSE: glue() would drop the leading newline
    data_line <- glue("\nData: {n_pt} PT obs, {n_meta} meta obs ({n_unique} metastases)", .trim = FALSE)
  }

  glue(
    "<{class(x)[1]}> '{x$name}'\n",
    "PT growth: '{x$pt_growth$name}'\n",
    "\t{param_pt}\n",
    "meta growth: '{x$meta_growth$name}'\n",
    "\t{param_meta}\n",
    "dissemination: '{x$dissemination$name}'\n",
    "\t{param_diss}",
    "{data_line}\n"
  )
}

#' Print ModelObject
#'
#' Prints a human-readable representation of a ModelObject to the console,
#' showing submodel names, parameter values, and data summary.
#'
#' @param x [ModelObject] The model object to print
#' @param ... Additional arguments (ignored)
#'
#' @return Invisibly returns the model object
#'
#' @seealso [toString.ModelObject()], [summary.ModelObject()]
#'
#' @examples
#' data <- DataIndiv(tumor_data = tibble::tibble(
#'   tumor_id = c(0, 1, 2),
#'   time = c(0, 365, 365),
#'   value = diam2cell(c(15, 5, 8))
#' ))
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12, data = data)
#' print(model)
#'
#' @export
print.ModelObject <- function(x, ...) {
  cat(toString(x))
  cat("\n")
  invisible(x)
}

#' Summary method for ModelObject
#'
#' Provides a comprehensive summary of the model including parameters,
#' submodels, data, and optimization status.
#'
#' @param object [ModelObject] The model object to summarize
#' @param ... Additional arguments (ignored)
#'
#' @return Invisibly returns the ModelObject
#'
#' @examples
#' data <- DataIndiv(tumor_data = tibble::tibble(
#'   tumor_id = c(0, 1, 2),
#'   time = c(0, 365, 365),
#'   value = diam2cell(c(15, 5, 8))
#' ))
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12, data = data)
#' summary(model)
#'
#' @export
summary.ModelObject <- function(object, ...) {
  cat("ModelObject Summary\n")
  cat("===================\n\n")

  cat("Model: ", object$name, "\n\n")

  # Parameters summary
  cat("Parameters:\n")
  cat("-----------\n")

  # Helper to format status for display (shared params have NA status)
  format_status <- function(status, type) {
    if (type == PARAM_TYPE_SHARED) return("(owner)")
    if (is.na(status)) return("NA")
    return(status)
  }

  # PT growth parameters
  cat("  Primary Tumor Growth (", object$pt_growth$name, "):\n", sep = "")
  pt_params <- object$pt_growth$parameters
  for (i in seq_along(pt_params$names)) {
    name <- pt_params$names[i]
    idx <- pt_params$idx[i]
    val <- object$parameters_value[idx]
    status <- pt_params$status[i]
    type <- pt_params$type[i]
    status_str <- format_status(status, type)
    cat("    ", name, " = ", format(val, scientific = TRUE, digits = 4),
        " [idx=", idx, ", ", type, "/", status_str, "]\n", sep = "")
  }

  # Meta growth parameters
  cat("  Metastasis Growth (", object$meta_growth$name, "):\n", sep = "")
  meta_params <- object$meta_growth$parameters
  for (i in seq_along(meta_params$names)) {
    name <- meta_params$names[i]
    idx <- meta_params$idx[i]
    val <- object$parameters_value[idx]
    status <- meta_params$status[i]
    type <- meta_params$type[i]
    status_str <- format_status(status, type)
    cat("    ", name, " = ", format(val, scientific = TRUE, digits = 4),
        " [idx=", idx, ", ", type, "/", status_str, "]\n", sep = "")
  }

  # Dissemination parameters
  cat("  Dissemination (", object$dissemination$name, "):\n", sep = "")
  diss_params <- object$dissemination$parameters
  for (i in seq_along(diss_params$names)) {
    name <- diss_params$names[i]
    idx <- diss_params$idx[i]
    val <- object$parameters_value[idx]
    status <- diss_params$status[i]
    type <- diss_params$type[i]
    status_str <- format_status(status, type)
    cat("    ", name, " = ", format(val, scientific = TRUE, digits = 4),
        " [idx=", idx, ", ", type, "/", status_str, "]\n", sep = "")
  }
  cat("\n")

  # Optimization summary
  optim_idx <- unique(c(
    get_idx_optim(object$pt_growth),
    get_idx_optim(object$meta_growth),
    get_idx_optim(object$dissemination)
  ))
  cat("Optimization:\n")
  cat("-------------\n")
  cat("  Parameters to optimize: ", length(optim_idx), "\n")
  if (length(optim_idx) > 0) {
    cat("  Parameter indices: ", toString(optim_idx), "\n")
  }
  cat("\n")

  # Data summary
  cat("Data:\n")
  cat("-----\n")
  if (!is.null(object$data) && nrow(object$data$tumor_data) > 0) {
    pt_obs <- sum(object$data$tumor_data$tumor_id == 0)
    meta_obs <- sum(object$data$tumor_data$tumor_id != 0)
    cat("  PT observations: ", pt_obs, "\n")
    cat("  Meta observations: ", meta_obs, "\n")
  } else {
    cat("  No data attached\n")
  }

  invisible(object)
}