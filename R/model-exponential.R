#' Exponential growth SubModel
#'
#' Creates a GrowthSubModel for exponential tumor growth.
#'
#' @param idx [numeric] Index of growth parameters V0 and alpha in the parameter vector
#'
#' @return [GrowthSubModel] A GrowthSubModel object representing exponential tumor growth
#'   (V0, alpha parametrization)
#'
#' @details
#' Exponential growth models unlimited tumor growth at a constant rate. Parameters:
#' - V0: initial tumor size (number of cells)
#' - alpha: growth rate (per unit time)
#'
#' The tumor size at time t is given by:
#' \deqn{V(t) = V_0 e^{\alpha t}}
#'
#' @seealso [Growth_Logistic()] for bounded growth, [Growth_Gompertz_alpha_K()] for
#'   Gompertz growth, [MetaModel_Exponential()], [PTModel_Exponential()]
#'
#' @examples
#' # Create an exponential growth SubModel
#' # Parameters V0 and alpha will be at indices 1 and 2 in the parameter vector
#' growth <- Growth_Exponential(idx = c(1, 2))
#' growth
#'
#' # Compute tumor size at various times
#' params <- c(1, 0.01)  # V0 = 1, alpha = 0.01
#' times <- seq(0, 100, by = 10)
#' sizes <- growth_exponential(times, params)
#'
#' @rdname exponential-functions
#' @export
Growth_Exponential <- function(idx) {
  .check_arg(idx, "numeric")
  .validate(idx, .validate_length, length = 2)

  self <- GrowthSubModel(
    name = "Exponential growth",
    parameters = ParameterObject(
      names = c("V0", "alpha"),
      idx = idx,
      type = c(PARAM_TYPE_OWNED, PARAM_TYPE_OWNED),
      status = c(PARAM_STATUS_OPTIM, PARAM_STATUS_OPTIM)
    ),
    growth_f = ModelFunction(
      name = "Exponential growth (V0, alpha parametrization)",
      parameters_number = 2L,
      result_dim = 1L,
      extra_args = FALSE,
      f = FunctionImpl("growth_exponential", "metamatsindiv", "R")
    ),
    time_f = ModelFunction(
      name = "Exponential time to growth (V0, alpha parametrization)",
      parameters_number = 2L,
      result_dim = 1L,
      extra_args = FALSE,
      f = FunctionImpl("time_exponential", "metamatsindiv", "R")
    )
  )

  return(self)
}

#' Exponential metastasis growth model
#'
#' Creates a GrowthMeta for exponential metastasis growth.
#'
#' @param idx [numeric] Index of growth parameters V0 and alpha in the parameter vector
#' @param type [character] Parameter type(s): "owned" or "shared". Either a vector of
#'   length matching number of parameters, or a single value applied to all parameters.
#'   Default: NULL (uses default types).
#' @param status [character] Parameter status(es): "fixed", "optim", "optim.log", etc.
#'   Either a vector of length matching number of parameters, or a single value applied
#'   to all parameters. Use NA for shared parameters. Default: NULL (uses default status).
#'
#' @return [GrowthMeta] A GrowthMeta object for metastases with exponential growth
#'
#' @seealso [Growth_Exponential()], [PTModel_Exponential()]
#'
#' @examples
#' # Metastases with their own parameters (V0, alpha at indices 3 and 4)
#' MetaModel_Exponential(idx = c(3, 4))
#'
#' # Metastases sharing the parameters of the primary tumor
#' MetaModel_Exponential(idx = c(1, 2), type = "shared", status = NA)
#'
#' @export
MetaModel_Exponential <- function(idx, type = NULL, status = NULL) {
  meta <- as.GrowthMeta(Growth_Exponential(idx), indep_growth = TRUE)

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


#' Exponential primary tumor growth model
#'
#' Creates a GrowthPT for exponential primary tumor growth.
#'
#' @param idx [numeric] Index of growth parameters V0 and alpha in the parameter vector
#'
#' @return [GrowthPT] A GrowthPT object for primary tumor with exponential growth
#'
#' @seealso [Growth_Exponential()], [MetaModel_Exponential()]
#'
#' @examples
#' # V0, alpha at indices 1 and 2 of the parameter vector
#' PTModel_Exponential(idx = c(1, 2))
#'
#' @export
PTModel_Exponential <- function(idx) {
  as.GrowthPT(Growth_Exponential(idx), pt_dim = 1, pt_dimnames = "Vp")
}

## R model functions ----

#' Exponential growth function
#'
#' Computes the tumor size at given times using exponential growth.
#'
#' @param x [numeric] Time values at which to compute tumor size
#' @param params [numeric] Vector of parameters (V0, alpha) where V0 is initial size
#'   and alpha is growth rate
#' @param birth_time [numeric] Birth time(s) for clinical time computation (unused)
#' @param t_diag [numeric] Diagnosis time for clinical time computation (unused)
#'
#' @return [numeric] Tumor sizes at times x
#'
#' @details
#' The analytic solution for exponential growth at time t is:
#' \deqn{V(t) = V_0 e^{\alpha t}}
#'
#' The birth_time and t_diag parameters are not used but are present to maintain a
#' consistent interface across all growth model functions, allowing them to be
#' called uniformly by the modeling framework.
#'
#' @name exponential-functions
#' @export
growth_exponential <- function(x, params, birth_time = NA, t_diag = NA) {
  params[1] * exp(params[2] * x)
}


#' Exponential time-to-growth function
#'
#' Computes the time needed to reach given tumor sizes using exponential growth.
#'
#' @param x [numeric] Target tumor sizes
#' @param params [numeric] Vector of parameters (V0, alpha) where V0 is initial size
#'   and alpha is growth rate
#' @param birth_time [numeric] Birth time(s) for clinical time computation (unused)
#' @param t_diag [numeric] Diagnosis time for clinical time computation (unused)
#'
#' @return [numeric] Times needed to reach sizes x
#'
#' @details
#' The analytic solution for the time to reach size V is:
#' \deqn{t(V) = \frac{1}{\alpha} \ln \frac{V}{V_0}}
#'
#' The birth_time and t_diag parameters are not used but are present to maintain a
#' consistent interface across all growth model functions.
#'
#' @rdname exponential-functions
#' @export
time_exponential <- function(x, params, birth_time = NA, t_diag = NA) {
  log(x / params[1]) / params[2]
}
