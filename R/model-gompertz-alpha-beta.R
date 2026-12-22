#' Gompertz growth SubModel (alpha, beta parametrization)
#'
#' Creates a GrowthSubModel for Gompertz tumor growth using the alpha, beta parametrization.
#'
#' @param idx [numeric] Index of growth parameters alpha and beta in the parameter vector
#'
#' @return [GrowthSubModel] A GrowthSubModel object representing Gompertz tumor growth
#'   (alpha, beta parametrization)
#'
#' @details
#' Gompertz growth models bounded tumor growth. Parameters:
#' - alpha: initial growth rate
#' - beta: growth rate decay parameter
#'
#' The carrying capacity is implicitly K = exp(alpha/beta).
#'
#' The tumor size at time t is given by:
#' \deqn{V(t) = \exp\left(\frac{\alpha (1 - e^{-\beta t})}{\beta}\right)}
#'
#' @seealso [Growth_Gompertz_alpha_K()] for alpha, K parametrization,
#'   [MetaModel_Gompertz_alpha_beta()], [PTModel_Gompertz_alpha_beta()]
#'
#' @examples
#' # Create a Gompertz growth SubModel (alpha, beta parametrization)
#' growth <- Growth_Gompertz_alpha_beta(idx = c(1, 2))
#' growth
#'
#' # Compute tumor size at various times using the R function
#' times <- seq(0, 5000, by = 500)
#' sizes <- gompertz_alpha_beta(times, alpha = 0.005, beta = 0.0001)
#'
#' @export
Growth_Gompertz_alpha_beta <- function(idx) {
  .check_arg(idx, "numeric")
  .validate(idx, .validate_length, length = 2)

  self <- GrowthSubModel(
    name = "Gompertz growth (alpha, beta)",
    parameters = ParameterObject(
      names = c("alpha", "beta"),
      idx = idx,
      type = c(PARAM_TYPE_OWNED, PARAM_TYPE_OWNED),
      status = c(PARAM_STATUS_OPTIM, PARAM_STATUS_OPTIM)
    ),
    growth_f = ModelFunction(
      name = "Gompertz growth (alpha, beta parametrization)",
      parameters_number = 2L,
      result_dim = 1L,
      extra_args = FALSE,
      f = FunctionImpl("growth_gompertz_alpha_beta", "metamatsindiv", "C")
    ),
    time_f = ModelFunction(
      name = "Gompertz time to growth (alpha, beta parametrization)",
      parameters_number = 2L,
      result_dim = 1L,
      extra_args = FALSE,
      f = FunctionImpl("time_gompertz_alpha_beta", "metamatsindiv", "C")
    )
  )

  class(self) <- c("Gompertz_alpha_beta", class(self))
  return(self)
}

#' Gompertz metastasis growth model (alpha, beta parametrization)
#'
#' Creates a GrowthMeta for Gompertz metastasis growth.
#'
#' @param idx [numeric] Index of growth parameters alpha and beta in the parameter vector
#' @param type [character] Parameter type(s): "owned" or "shared". Either a vector of
#'   length matching number of parameters, or a single value applied to all parameters.
#'   Default: NULL (uses default types).
#' @param status [character] Parameter status(es): "fixed", "optim", "optim.log", etc.
#'   Either a vector of length matching number of parameters, or a single value applied
#'   to all parameters. Use NA for shared parameters. Default: NULL (uses default status).
#'
#' @return [GrowthMeta] A GrowthMeta object for metastases with Gompertz growth
#'
#' @seealso [Growth_Gompertz_alpha_beta()], [PTModel_Gompertz_alpha_beta()]
#'
#' @examples
#' # Metastases with their own parameters (alpha, beta at indices 3 and 4)
#' MetaModel_Gompertz_alpha_beta(idx = c(3, 4))
#'
#' # Metastases sharing the parameters of the primary tumor
#' MetaModel_Gompertz_alpha_beta(idx = c(1, 2), type = "shared", status = NA)
#'
#' @export
MetaModel_Gompertz_alpha_beta <- function(idx, type = NULL, status = NULL) {
  meta <- as.GrowthMeta(Growth_Gompertz_alpha_beta(idx), indep_growth = TRUE)

  # Apply type if provided
  if (!is.null(type)) {
    .check_arg(type, "character")
    if (length(type) == 1) {
      type <- rep(type, length(meta$parameters$names))
    }
    if (length(type) != length(meta$parameters$names)) {
      cli::cli_abort(c(
        "{.arg type} must have length 1 or {length(meta$parameters$names)}",
        "x" = "You provided length {length(type)}"
      ))
    }
    meta$parameters$type <- type
  }

  # Apply status if provided
  if (!is.null(status)) {
    if (length(status) == 1) {
      status <- rep(status, length(meta$parameters$names))
    }
    if (length(status) != length(meta$parameters$names)) {
      cli::cli_abort(c(
        "{.arg status} must have length 1 or {length(meta$parameters$names)}",
        "x" = "You provided length {length(status)}"
      ))
    }
    meta$parameters$status <- status
  }

  return(meta)
}


#' Gompertz primary tumor growth model (alpha, beta parametrization)
#'
#' Creates a GrowthPT for Gompertz primary tumor growth.
#'
#' @param idx [numeric] Index of growth parameters alpha and beta in the parameter vector
#'
#' @return [GrowthPT] A GrowthPT object for primary tumor with Gompertz growth
#'
#' @seealso [Growth_Gompertz_alpha_beta()], [MetaModel_Gompertz_alpha_beta()]
#'
#' @examples
#' # alpha, beta at indices 1 and 2 of the parameter vector
#' PTModel_Gompertz_alpha_beta(idx = c(1, 2))
#'
#' @export
PTModel_Gompertz_alpha_beta <- function(idx) {
  as.GrowthPT(Growth_Gompertz_alpha_beta(idx), pt_dim = 1, pt_dimnames = "Vp")
}

## R functions ----

#' Gompertz growth function (alpha, beta parametrization)
#'
#' Computes tumor size at given times using Gompertz growth.
#'
#' @param x [numeric] Time values at which to compute tumor size
#' @param alpha [numeric] Initial growth rate
#' @param beta [numeric] Growth rate decay parameter
#'
#' @return [numeric] Tumor sizes at times x
#'
#' @details
#' The analytic solution for Gompertz growth at time t is:
#' \deqn{V(t) = \exp\left(\frac{\alpha (1 - e^{-\beta t})}{\beta}\right)}
#'
#' @seealso [gompertz_alpha_K()] for alternative parametrization,
#'   [time_gompertz_alpha_beta()] for inverse function
#'
#' @examples
#' # Compute tumor size at different times
#' times <- c(0, 100, 500, 1000, 2000)
#' sizes <- gompertz_alpha_beta(times, alpha = 0.005, beta = 0.0001)
#'
#' # Carrying capacity is exp(alpha/beta)
#' K <- exp(0.005 / 0.0001)  # ~5.18e21
#'
#' @export
gompertz_alpha_beta <- function(x, alpha, beta) {
  exp(alpha * (1 - exp(-beta * pmax(x, 0))) / beta)
}


#' Gompertz time-to-growth function (alpha, beta parametrization)
#'
#' Computes the time needed to reach given tumor sizes using Gompertz growth.
#'
#' @param x [numeric] Target tumor sizes
#' @param alpha [numeric] Initial growth rate
#' @param beta [numeric] Growth rate decay parameter
#'
#' @return [numeric] Times needed to reach sizes x; `Inf` for sizes at or above
#'   the carrying capacity exp(alpha / beta), which are never reached
#'
#' @details
#' The analytic solution for the time to reach size V is:
#' \deqn{t(V) = -\frac{\log\left(1 - \frac{\beta \log V}{\alpha}\right)}{\beta}}
#'
#' @seealso [time_gompertz_alpha_K()] for alternative parametrization,
#'   [gompertz_alpha_beta()] for inverse function
#'
#' @examples
#' # How long to reach certain tumor sizes?
#' sizes <- c(1e6, 1e9, 1e12)
#' times <- time_gompertz_alpha_beta(sizes, alpha = 0.005, beta = 0.0001)
#'
#' # Verify round-trip
#' original_times <- c(100, 500, 1000)
#' sizes <- gompertz_alpha_beta(original_times, 0.005, 0.0001)
#' time_gompertz_alpha_beta(sizes, 0.005, 0.0001)  # Returns original_times
#'
#' @export
time_gompertz_alpha_beta <- function(x, alpha, beta) {
  u <- -beta * log(pmax(x, 1)) / alpha
  # Never reached at or above the carrying capacity K = exp(alpha / beta).
  ifelse(u > -1, -log1p(u) / beta, Inf)
}
