#' DataIndiv
#'
#' Creates an object of class DataIndiv. This class holds clinical data for a
#' single patient, including tumor measurements, time-to-event data, and covariates.
#'
#' @param tumor_data \[data.frame\] Longitudinal tumor data with columns:
#'   - `tumor_id` \[integer\]: 0 for primary tumor, positive integers for metastases
#'   - `time` \[numeric\]: time of observation in days (0 = diagnosis)
#'   - `value` \[numeric\]: tumor size in number of cells
#'   - `dim` \[integer, optional\]: dimension index for multi-dimensional models
#' @param tte_data \[data.frame\] Time to event data with columns:
#'   - `event_id` \[integer\]: identifier for the event type
#'   - `time` \[numeric\]: time of event in days
#'   - `event` \[integer\]: event indicator (1 = event occurred, 0 = censored)
#' @param covariates \[data.frame\] Patient-level covariates (e.g., age, weight,
#'   genetic markers). One row per patient with any columns needed for modeling.
#' @return [DataIndiv] A newly created DataIndiv object containing:
#'   - `tumor_data`: tibble of tumor observations
#'   - `tte_data`: tibble of time-to-event data
#'   - `covariates`: tibble of patient covariates
#'
#' @details
#' DataIndiv is the standard data container for patient-level data in metamatsindiv.
#' It stores tumor size measurements over time and optionally time-to-event data.
#'
#' **Tumor Data Requirements:**
#'
#' The `tumor_data` data frame encodes all tumor observations:
#' - `tumor_id = 0`: Primary tumor measurements
#' - `tumor_id > 0`: Metastasis measurements (each metastasis has unique ID)
#' - `time = 0`: Time of diagnosis (reference point)
#' - `value`: Size in number of cells (use [diam2cell()] to convert from diameter)
#'
#' **Minimal Requirements:**
#'
#' For basic model operations:
#' - At least one entry with `tumor_id = 0` and `time = 0` (PT size at diagnosis)
#'
#' For fitting operations:
#' - PT size at diagnosis (`tumor_id = 0`, `time = 0`)
#' - At least one metastasis observation (`tumor_id > 0`, `time > 0`)
#'
#' **Time Convention:**
#'
#' Time is measured in days from diagnosis:
#' - `time = 0`: diagnosis
#' - `time = 365`: one year after diagnosis
#' - `time < 0`: before diagnosis (e.g., retrospective imaging)
#'
#' **Size Convention:**
#'
#' Sizes are in number of cells. Use helper functions to convert:
#' - [diam2cell()]: diameter (mm) -> cells
#' - [cell2diam()]: cells -> diameter (mm)
#'
#' @seealso [ModelObject] for using data in models,
#'   [diam2cell()], [cell2diam()] for size conversions,
#'   [get_data_tumor()], [set_data_tumor()] for accessing/modifying data
#'
#' @examples
#' # Create data with primary tumor size at diagnosis
#' data <- DataIndiv(tumor_data = tibble::tibble(
#'   tumor_id = 0,
#'   time = 0,
#'   value = diam2cell(15)  # 15mm tumor converted to cells
#' ))
#'
#' # Data with metastases observations at 1 year
#' data_mets <- DataIndiv(tumor_data = tibble::tibble(
#'   tumor_id = c(0, 1, 2, 3),
#'   time = c(0, 365, 365, 365),
#'   value = c(diam2cell(15), diam2cell(5), diam2cell(8), diam2cell(3))
#' ))
#'
#' # Access data
#' get_data_tumor(data_mets)
#'
#' @export
DataIndiv <- function(tumor_data, tte_data, covariates) {

  if(!rlang::is_missing(tumor_data)) {
    .check_arg(tumor_data, "data.frame")
    .validate(tumor_data, .validate_tumor_data)
    tumor_data <- .prepare_tumor_data(tumor_data)
  } else {
    tumor_data <- tibble::tibble(
      tumor_id = numeric(),
      dim = numeric(),
      time = numeric(),
      value = numeric()
    )
  }

  if(!rlang::is_missing(tte_data)){
    .check_arg(tte_data, "data.frame")
    tte_data <- tibble::as_tibble(tte_data)
  } else {
    tte_data <- tibble::tibble(
      event_id = numeric(),
      time = numeric(),
      event = numeric()
    )
  }

  if(!rlang::is_missing(covariates)){
    .check_arg(covariates, "data.frame")
    covariates <- tibble::as_tibble(covariates)
  } else {
    covariates <- tibble::tibble()
  }

  self <- list(
    tumor_data = tumor_data,
    tte_data = tte_data,
    covariates = covariates
  )
  class(self) <- "DataIndiv"
  return(self)
}

#' Prepare a dataframe to be used as tumor data
#'
#' @param data \[data.frame\] The dataset to prepare
#'
#' @return A tibble with the following columns:
#'   tumor_id \[numeric\], dim \[numeric\], time \[numeric\], value \[numeric\]
#' @keywords internal
.prepare_tumor_data <- function(data) {
  .check_arg(data, "data.frame")
  .validate(data, .validate_tumor_data)

  cols <- c("tumor_id", "time", "value")
  if("dim" %in% colnames(data)){
    dim <- data$dim
  } else {
    dim <- 1
  }

  df_new <- dplyr::mutate(
    tibble::as_tibble(data)[, cols],
    dim = dim,
    .after = 1
  )

  return(df_new)
}


#' @rdname dot-minimal_pt_data
#' @param self \[DataIndiv\] The data object to be validated
#' @param ... Additional arguments (ignored)
#' @export
.minimal_pt_data.DataIndiv <- function(self, ...) {
  ## Incorrect size at diagnosis for the PT
  diag_rows <- dplyr::filter(self$tumor_data, .data[["tumor_id"]] == 0, .data[["time"]] == 0)
  if (nrow(diag_rows) != 1) {
    stop_data_missing_pt_diag(nrow(diag_rows))
  }

  return(TRUE)
}

#' @rdname dot-minimal_tumor_data
#'
#' @param self \[DataIndiv\] The data object to be validated
#' @param ... Additional arguments (ignored)
#'
#' @return TRUE if data is valid, an error message (character vector) otherwise
#'
#' @details Valid data must contain:
#' - At least one record at TIME 0 for tumor with ID 0 (PT size at diagnosis)
#' - At least one record at TIME > 0 for a tumor with ID non 0 (one meta observation)
#'
#' @export
.minimal_tumor_data.DataIndiv <- function(self, ...) {
  ## Incorrect size at diagnosis for the PT
  diag_rows <- dplyr::filter(self$tumor_data, .data[["tumor_id"]] == 0, .data[["time"]] == 0)
  if (nrow(diag_rows) != 1) {
    stop_data_missing_pt_diag(nrow(diag_rows))
  }

  ## No meta size
  meta_rows <- dplyr::filter(self$tumor_data, .data[["tumor_id"]] != 0, .data[["time"]] > 0)
  if (nrow(meta_rows) == 0) {
    stop_data_missing_meta()
  }

  return(TRUE)
}

#' @export
get_data_tumor.DataIndiv <- function(self, ...) {
  return(self$tumor_data)
}

#' @export
get_data_tte.DataIndiv <- function(self, ...) {
  return(self$tte_data)
}

#' @export
get_covariates.DataIndiv <- function(self, ...) {
  return(self$covariates)
}


#' @rdname set_data
#' @export
set_data.DataIndiv <- function(self, tumor, tte, ...) {

  if (all(rlang::is_missing(tumor), rlang::is_missing(tte))) {
    stop_data_missing_arg(c("tumor", "tte"))
  }

  if (!rlang::is_missing(tumor)) {
    self <- set_data_tumor(self, tumor)
  }

  if (!rlang::is_missing(tte)) {
    self <- set_data_tte(self, tte)
  }

  self
}


#' @export
set_data_tumor.DataIndiv <- function(self, data, ...) {
  .check_arg(data, "data.frame")
  .validate(data, .validate_tumor_data)

  self$tumor_data <- .prepare_tumor_data(data)

  self
}

#' @export
set_data_tte.DataIndiv <- function(self, data, ...) {
  .check_arg(data, "data.frame")

  self$tte_data <- data

  self
}

#' @export
toString.DataIndiv <- function(x, ...) {
  n_pt <- sum(x$tumor_data$tumor_id == 0)
  n_meta <- sum(x$tumor_data$tumor_id != 0)
  n_unique_meta <- length(unique(x$tumor_data$tumor_id[x$tumor_data$tumor_id != 0]))
  as.character(glue::glue("<DataIndiv> {n_pt} PT obs, {n_meta} meta obs ({n_unique_meta} metastases)"))
}

#' @export
print.DataIndiv <- function(x, ...) {
  cat(toString(x))
  cat("\n")

  # PT data summary
  pt_data <- x$tumor_data[x$tumor_data$tumor_id == 0, ]
  if (nrow(pt_data) > 0) {
    cat("  PT observations:\n")
    cat("    Times: ", toString(unique(pt_data$time)), "\n")
  }

  # Meta data summary
  meta_data <- x$tumor_data[x$tumor_data$tumor_id != 0, ]
  if (nrow(meta_data) > 0) {
    cat("  Meta observations:\n")
    cat("    Times: ", toString(unique(meta_data$time)), "\n")
    cat("    Metastases: ", length(unique(meta_data$tumor_id)), "\n")
  }

  # TTE summary
  if (nrow(x$tte_data) > 0) {
    cat("  TTE events: ", nrow(x$tte_data), "\n")
  }

  # Covariates summary (saved objects may lack the covariates field)
  if (!is.null(x$covariates) && nrow(x$covariates) > 0) {
    cat("  Covariates: ", ncol(x$covariates), " variables\n")
  }

  invisible(x)
}

#' Summary method for DataIndiv
#'
#' Provides a summary of the patient data including tumor measurements and
#' time-to-event information.
#'
#' @param object [DataIndiv] The data object to summarize
#' @param ... Additional arguments (ignored)
#'
#' @return Invisibly returns the DataIndiv object
#'
#' @examples
#' data <- DataIndiv(tumor_data = tibble::tibble(
#'   tumor_id = c(0, 1, 2),
#'   time = c(0, 365, 365),
#'   value = diam2cell(c(15, 5, 8))
#' ))
#' summary(data)
#'
#' @export
summary.DataIndiv <- function(object, ...) {
  cat("DataIndiv Summary\n")
  cat("=================\n\n")

  # PT data
  pt_data <- object$tumor_data[object$tumor_data$tumor_id == 0, ]
  cat("Primary Tumor:\n")
  if (nrow(pt_data) > 0) {
    cat("  Observations: ", nrow(pt_data), "\n")
    cat("  Time range: [", min(pt_data$time), ", ", max(pt_data$time), "] days\n", sep = "")
    cat("  Size range: [", format(min(pt_data$value), scientific = TRUE, digits = 3),
        ", ", format(max(pt_data$value), scientific = TRUE, digits = 3), "] cells\n", sep = "")
    if (any(pt_data$time == 0)) {
      diag_size <- pt_data$value[pt_data$time == 0][1]
      cat("  Size at diagnosis: ", format(diag_size, scientific = TRUE, digits = 3),
          " cells (~", round(cell2diam(diag_size), 1), " mm)\n", sep = "")
    }
  } else {
    cat("  No PT observations\n")
  }
  cat("\n")

  # Meta data
  meta_data <- object$tumor_data[object$tumor_data$tumor_id != 0, ]
  cat("Metastases:\n")
  if (nrow(meta_data) > 0) {
    n_meta <- length(unique(meta_data$tumor_id))
    cat("  Number of metastases: ", n_meta, "\n")
    cat("  Total observations: ", nrow(meta_data), "\n")
    cat("  Observation times: ", toString(unique(meta_data$time)), " days\n", sep = "")
    cat("  Size range: [", format(min(meta_data$value), scientific = TRUE, digits = 3),
        ", ", format(max(meta_data$value), scientific = TRUE, digits = 3), "] cells\n", sep = "")
  } else {
    cat("  No metastasis observations\n")
  }
  cat("\n")

  # TTE data
  cat("Time-to-Event:\n")
  if (nrow(object$tte_data) > 0) {
    cat("  Events recorded: ", nrow(object$tte_data), "\n")
  } else {
    cat("  No TTE data\n")
  }
  cat("\n")

  # Covariates (saved objects may lack the covariates field)
  cat("Covariates:\n")
  if (!is.null(object$covariates) && nrow(object$covariates) > 0) {
    cat("  Variables: ", ncol(object$covariates), "\n")
    cat("  Names: ", toString(names(object$covariates)), "\n")
  } else {
    cat("  No covariates\n")
  }

  invisible(object)
}

#' Convert DataIndiv to tibble
#'
#' Extracts tumor data, time-to-event data, or covariates from a DataIndiv object as a tibble.
#'
#' @param x [DataIndiv] The data object to convert
#' @param what \[character\] Which data to extract: "tumor" (default), "tte", or "covariates"
#' @param ... Additional arguments (ignored)
#'
#' @return A tibble containing the requested data:
#'   - For "tumor": columns tumor_id, dim, time, value
#'   - For "tte": columns event_id, time, event
#'   - For "covariates": covariate columns (may be empty)
#'
#' @examples
#' data <- DataIndiv(tumor_data = tibble::tibble(
#'   tumor_id = c(0, 1, 2),
#'   time = c(0, 365, 365),
#'   value = diam2cell(c(15, 5, 8))
#' ))
#'
#' # Get tumor data as tibble
#' tibble::as_tibble(data)
#'
#' # Get TTE data
#' tibble::as_tibble(data, what = "tte")
#'
#' @importFrom tibble as_tibble
#' @export
as_tibble.DataIndiv <- function(x, what = c("tumor", "tte", "covariates"), ...) {
  what <- match.arg(what)

  if (what == "tumor") {
    return(x$tumor_data)
  } else if (what == "tte") {
    return(x$tte_data)
  } else {
    return(x$covariates)
  }
}