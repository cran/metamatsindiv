#' Logistic growth SubModel
#'
#' Creates a GrowthSubModel for logistic tumor growth with carrying capacity.
#'
#' @param idx [numeric] Index of growth parameters V0 (initial size), r (growth rate)
#'   and K (carrying capacity) in the parameter vector
#'
#' @return [GrowthSubModel] A GrowthSubModel object representing logistic tumor growth
#'
#' @details
#' Logistic growth models tumor growth with a carrying capacity K. Parameters:
#' - V0: initial tumor size (number of cells)
#' - r: intrinsic growth rate
#' - K: carrying capacity (maximum tumor size)
#'
#' The tumor size at time t is given by:
#' \deqn{V(t) = \frac{K}{1 + \frac{K - V_0}{V_0} e^{-rt}}}
#'
#' @seealso [Growth_Exponential()] for unlimited growth, [Growth_Gompertz_alpha_K()]
#'   for Gompertz growth, [MetaModel_Logistic()], [PTModel_Logistic()]
#'
#' @examples
#' # Create a logistic growth SubModel
#' # Parameters V0, r, K will be at indices 1, 2, 3 in the parameter vector
#' growth <- Growth_Logistic(idx = c(1, 2, 3))
#' growth
#'
#' # Compute tumor size at various times
#' params <- c(1, 0.01, 1e12)  # V0 = 1, r = 0.01, K = 1e12
#' times <- seq(0, 500, by = 50)
#' sizes <- growth_logistic(times, params)
#'
#' @rdname logistic-functions
#' @export
Growth_Logistic <- function(idx) {
  .check_arg(idx, "numeric")
  .validate(idx, .validate_length, length = 3)

  self <- GrowthSubModel(
    name = "Logistic growth",
    parameters = ParameterObject(
      names = c("V0", "r", "K"),
      idx = idx,
      type = c(PARAM_TYPE_OWNED, PARAM_TYPE_OWNED, PARAM_TYPE_OWNED),
      status = c(PARAM_STATUS_OPTIM, PARAM_STATUS_OPTIM, PARAM_STATUS_OPTIM)
    ),
    growth_f = ModelFunction(
      name = "Logistic growth",
      parameters_number = 3L,
      result_dim = 1L,
      extra_args = FALSE,
      f = FunctionImpl("growth_logistic", "metamatsindiv", "R")
    ),
    time_f = ModelFunction(
      name = "Logistic time to growth",
      parameters_number = 3L,
      result_dim = 1L,
      extra_args = FALSE,
      f = FunctionImpl("time_logistic", "metamatsindiv", "R")
    )
  )

  return(self)
}

#' Logistic metastasis growth model
#'
#' Creates a GrowthMeta for logistic metastasis growth.
#'
#' @param idx [numeric] Index of growth parameters V0, r and K in the parameter vector
#' @param type [character] Parameter type(s): "owned" or "shared". Either a vector of
#'   length matching number of parameters, or a single value applied to all parameters.
#'   Default: NULL (uses default types).
#' @param status [character] Parameter status(es): "fixed", "optim", "optim.log", etc.
#'   Either a vector of length matching number of parameters, or a single value applied
#'   to all parameters. Use NA for shared parameters. Default: NULL (uses default status).
#'
#' @return [GrowthMeta] A GrowthMeta object for metastases with logistic growth
#'
#' @seealso [Growth_Logistic()], [PTModel_Logistic()]
#'
#' @examples
#' # V0, r and K at indices 4 to 6 of the parameter vector
#' MetaModel_Logistic(idx = c(4, 5, 6))
#'
#' @export
MetaModel_Logistic <- function(idx, type = NULL, status = NULL) {
  meta <- as.GrowthMeta(Growth_Logistic(idx), indep_growth = TRUE)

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

#' Logistic primary tumor growth model
#'
#' Creates a GrowthPT for logistic primary tumor growth.
#'
#' @param idx [numeric] Index of growth parameters V0, r and K in the parameter vector
#'
#' @return [GrowthPT] A GrowthPT object for primary tumor with logistic growth
#'
#' @seealso [Growth_Logistic()], [MetaModel_Logistic()]
#'
#' @examples
#' # V0, r and K at indices 1 to 3 of the parameter vector
#' PTModel_Logistic(idx = c(1, 2, 3))
#'
#' @export
PTModel_Logistic <- function(idx) {
  as.GrowthPT(Growth_Logistic(idx), pt_dim = 1, pt_dimnames = "Vp")
}


## R model functions ----

#' Logistic growth function
#'
#' Computes the tumor size at given times using logistic growth.
#'
#' @param x [numeric] Time values at which to compute tumor size
#' @param params [numeric] Vector of parameters (V0, r, K) where V0 is initial size,
#'   r is growth rate, and K is carrying capacity
#' @param birth_time [numeric] Birth time(s) for clinical time computation (unused)
#' @param t_diag [numeric] Diagnosis time for clinical time computation (unused)
#'
#' @return [numeric] Tumor sizes at times x
#'
#' @details
#' The analytic solution for logistic growth at time t is:
#' \deqn{V(t) = \frac{K}{1 + \frac{K - V_0}{V_0} e^{-rt}}}
#'
#' The birth_time and t_diag parameters are not used but are present to maintain a
#' consistent interface across all growth model functions, allowing them to be
#' called uniformly by the modeling framework.
#'
#' @name logistic-functions
#' @export
growth_logistic <- function(x, params, birth_time = NA, t_diag = NA) {
  params[3] / (1 + (params[3] - params[1]) * exp(-params[2] * x) / params[1])
}

#' Logistic time-to-growth function
#'
#' Computes the time needed to reach given tumor sizes using logistic growth.
#'
#' @param x [numeric] Target tumor sizes
#' @param params [numeric] Vector of parameters (V0, r, K) where V0 is initial size,
#'   r is growth rate, and K is carrying capacity
#' @param birth_time [numeric] Birth time(s) for clinical time computation (unused)
#' @param t_diag [numeric] Diagnosis time for clinical time computation (unused)
#'
#' @return [numeric] Times needed to reach sizes x
#'
#' @details
#' The analytic solution for the time to reach size V is:
#' \deqn{t(V) = -\frac{1}{r} \ln \left( \frac{V_0 (K/V - 1)}{K - V_0} \right)}
#'
#' The birth_time and t_diag parameters are not used but are present to maintain a
#' consistent interface across all growth model functions.
#'
#' @rdname logistic-functions
#' @export
time_logistic <- function(x, params, birth_time = NA, t_diag = NA) {
  -log(params[1] * (params[3] / x - 1) / (params[3] - params[1])) / params[2]
}
