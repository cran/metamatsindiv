#' Model options
#'
#' Creates an Option object to configure model behavior and fitting options.
#'
#' @param extra [list] Additional named options for custom model configurations.
#'   These options are stored and can be accessed by their names. Default: empty list.
#'
#' @return [Option] A newly created Option object (a list with class "Option")
#'
#' @details
#' Option objects configure various aspects of model behavior. They are stored
#' in [ModelObject] and consulted during simulation and fitting operations.
#'
#' **Extensibility:**
#'
#' Custom options can be passed via the `extra` parameter for model configurations.
#' These options are stored in the `extra` field and can be accessed by name.
#' This allows extending model behavior without modifying the Option class.
#'
#' @seealso [ModelObject] for where options are used
#'
#' @examples
#' # Create with default options
#' opts <- Option()
#'
#' # Custom options
#' opts <- Option(extra = list(my_custom_option = "value"))
#' opts$extra$my_custom_option
#'
#' @export
Option <- function(extra = list()) {
  .check_arg(extra, "list")

  self <- list(
    extra = extra
  )
  class(self) <- "Option"
  return(self)
}

#' @export
toString.Option <- function(x, ...) {
  n_extra <- length(x$extra)
  as.character(glue::glue("<Option> {n_extra} extra option(s)"))
}

#' @export
print.Option <- function(x, ...) {
  cat(toString(x))
  cat("\n")
  if (length(x$extra) > 0) {
    for (name in names(x$extra)) {
      val <- x$extra[[name]]
      if (is.logical(val)) {
        cat("  ", name, ": ", val, "\n", sep = "")
      } else {
        cat("  ", name, ": ", toString(val), "\n", sep = "")
      }
    }
  }
  invisible(x)
}