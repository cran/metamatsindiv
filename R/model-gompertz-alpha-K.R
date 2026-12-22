#' Gompertz growth SubModel (alpha, K parametrization)
#'
#' Creates a GrowthSubModel for Gompertz tumor growth using the alpha, K parametrization.
#'
#' @param idx [numeric] Index of growth parameters alpha and K in the parameter vector
#'
#' @return [GrowthSubModel] A GrowthSubModel object representing Gompertz tumor growth
#'   (alpha, K parametrization)
#'
#' @details
#' Gompertz growth models bounded tumor growth with a carrying capacity K. Parameters:
#' - alpha: growth rate parameter
#' - K: carrying capacity (maximum tumor size)
#'
#' The tumor size at time t is given by:
#' \deqn{V(t) = \exp\left(\log K \left(1 - e^{-\alpha t / \log K}\right)\right)}
#'
#' @seealso [Growth_Gompertz_alpha_beta()] for alternative parametrization,
#'   [Growth_Exponential()] for unlimited growth, [Growth_Logistic()] for logistic growth,
#'   [MetaModel_Gompertz_alpha_K()], [PTModel_Gompertz_alpha_K()]
#'
#' @examples
#' # Create a Gompertz growth SubModel (alpha, K parametrization)
#' # Parameters alpha and K will be at indices 1 and 2
#' growth <- Growth_Gompertz_alpha_K(idx = c(1, 2))
#' growth
#'
#' # Compute tumor size at various times
#' times <- seq(0, 5000, by = 500)
#' sizes <- gompertz_alpha_K(times, alpha = 0.003, K = 1e12)
#'
#' @export
Growth_Gompertz_alpha_K <- function(idx) {
  .check_arg(idx, "numeric")
  .validate(idx, .validate_length, length = 2)

  self <- GrowthSubModel(
    name = "Gompertz growth (alpha, K)",
    parameters = ParameterObject(
      names = c("alpha", "K"),
      idx = idx,
      type = c(PARAM_TYPE_OWNED, PARAM_TYPE_OWNED),
      status = c(PARAM_STATUS_OPTIM, PARAM_STATUS_FIXED)
    ),
    growth_f = ModelFunction(
      name = "Gompertz growth (alpha, K parametrization)",
      parameters_number = 2L,
      result_dim = 1L,
      extra_args = FALSE,
      f = FunctionImpl("growth_gompertz_alpha_K", "metamatsindiv", "C")
    ),
    time_f = ModelFunction(
      name = "Gompertz time to growth (alpha, K parametrization)",
      parameters_number = 2L,
      result_dim = 1L,
      extra_args = FALSE,
      f = FunctionImpl("time_gompertz_alpha_K", "metamatsindiv", "C")
    )
  )

  class(self) <- c("Gompertz_alpha_K", class(self))
  return(self)
}



#' Gompertz metastasis growth model (alpha, K parametrization)
#'
#' Creates a GrowthMeta for Gompertz metastasis growth.
#'
#' @param idx [numeric] Index of growth parameters alpha and K in the parameter vector
#' @param type [character] Parameter type(s): "owned" or "shared". Either a vector of
#'   length matching number of parameters, or a single value applied to all parameters.
#'   Default: NULL (uses default types).
#' @param status [character] Parameter status(es): "fixed", "optim", "optim.log", etc.
#'   Either a vector of length matching number of parameters, or a single value applied
#'   to all parameters. Use NA for shared parameters. Default: NULL (uses default status).
#'
#' @return [GrowthMeta] A GrowthMeta object for metastases with Gompertz growth
#'
#' @details
#' The type and status parameters allow easy creation of models with shared parameters:
#'
#' ```r
#' # Share growth parameters with PT (typical use case)
#' meta <- MetaModel_Gompertz_alpha_K(idx = c(1, 2), type = "shared", status = NA)
#' ```
#'
#' @seealso [Growth_Gompertz_alpha_K()], [PTModel_Gompertz_alpha_K()]
#'
#' @examples
#' # Metastases with their own parameters (alpha, K at indices 3 and 4)
#' MetaModel_Gompertz_alpha_K(idx = c(3, 4))
#'
#' # Metastases sharing the parameters of the primary tumor
#' MetaModel_Gompertz_alpha_K(idx = c(1, 2), type = "shared", status = NA)
#'
#' @export
MetaModel_Gompertz_alpha_K <- function(idx, type = NULL, status = NULL) {
  meta <- as.GrowthMeta(Growth_Gompertz_alpha_K(idx), indep_growth = TRUE)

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


#' Gompertz primary tumor growth model (alpha, K parametrization)
#'
#' Creates a GrowthPT for Gompertz primary tumor growth.
#'
#' @param idx [numeric] Index of growth parameters alpha and K in the parameter vector
#'
#' @return [GrowthPT] A GrowthPT object for primary tumor with Gompertz growth
#'
#' @seealso [Growth_Gompertz_alpha_K()], [MetaModel_Gompertz_alpha_K()]
#'
#' @examples
#' # alpha, K at indices 1 and 2 of the parameter vector
#' PTModel_Gompertz_alpha_K(idx = c(1, 2))
#'
#' @export
PTModel_Gompertz_alpha_K <- function(idx) {
  as.GrowthPT(Growth_Gompertz_alpha_K(idx), pt_dim = 1, pt_dimnames = "Vp")
}


#' Compute alpha parameter from doubling time
#'
#' Computes the Gompertz growth rate parameter alpha from an observed tumor
#' doubling time at diagnosis.
#'
#' @param self [ModelObject] Model object with Gompertz alpha, K growth
#' @param doubling_time [numeric] Observed tumor doubling time at diagnosis
#'
#' @return [ModelObject] Updated model object with computed alpha value
#'
#' @details
#' This function calculates the growth rate parameter alpha such that the
#' tumor would double in size over the specified doubling time at its current
#' size (diagnosis size). The tumor size at diagnosis must be less than half
#' the carrying capacity K.
#'
#' @seealso [Growth_Gompertz_alpha_K()]
#'
#' @examples
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, data = breast_simple)
#' # Growth rate for a PT that doubles its volume in 60 days at diagnosis
#' model <- alpha_from_doubling_time(model, doubling_time = 60)
#' get_param_value(model, "alpha")
#'
#' @export
alpha_from_doubling_time <- function(self, doubling_time) {
  .check_arg(self, "ModelObject")
  .check_arg(doubling_time, "numeric")
  .validate(doubling_time, .validate_length)

  if (!is(self$pt_growth, "Gompertz_alpha_K")) {
    stop_model_incompatible_type("Gompertz_alpha_K", class(self$pt_growth)[1], "PT growth model")
  }

  pt_param <- self$pt_growth$parameters
  idx_alpha <- pt_param$idx[pt_param$names == "alpha"]
  idx_K <- pt_param$idx[pt_param$names == "K"]

  K <- self$parameters_value[idx_K]
  size_diag <- get_size_diag(self)

  if (size_diag * 2 >= K | size_diag >= K)
    stop_size_too_big_for_doubling_time(size_diag, K)

  alpha <- log((1 - log(size_diag) / log(K)) / (1 - log(2 * size_diag) / log(K))) * log(K) / doubling_time

  self$parameters_value[idx_alpha] <- alpha

  return(self)
}

## R functions ----

#' Gompertz growth function (alpha, K parametrization)
#'
#' Computes tumor size at given times using Gompertz growth.
#'
#' @param x [numeric] Time values at which to compute tumor size
#' @param alpha [numeric] Growth rate parameter
#' @param K [numeric] Carrying capacity (maximum tumor size)
#'
#' @return [numeric] Tumor sizes at times x
#'
#' @details
#' The analytic solution for Gompertz growth at time t is:
#' \deqn{V(t) = \exp\left(\log K \left(1 - e^{-\alpha t / \log K}\right)\right)}
#'
#' @seealso [gompertz_alpha_beta()] for alternative parametrization,
#'   [time_gompertz_alpha_K()] for inverse function
#'
#' @examples
#' # Diameter (mm) of a tumor grown from one cell, after 0, 1000 and 2000 days
#' cell2diam(gompertz_alpha_K(c(0, 1000, 2000), alpha = 0.02, K = 1e12))
#'
#' @export
gompertz_alpha_K <- function(x, alpha, K) {
  gompertz_alpha_beta(x, alpha, alpha / log(K))
}


#' Gompertz time-to-growth function (alpha, K parametrization)
#'
#' Computes the time needed to reach given tumor sizes using Gompertz growth.
#'
#' @param x [numeric] Target tumor sizes
#' @param alpha [numeric] Growth rate parameter
#' @param K [numeric] Carrying capacity (maximum tumor size)
#'
#' @return [numeric] Times needed to reach sizes x
#'
#' @details
#' The analytic solution for the time to reach size V is:
#' \deqn{t(V) = -\frac{\log K \cdot \log\left(1 - \frac{\log V}{\log K}\right)}{\alpha}}
#'
#' @seealso [time_gompertz_alpha_beta()] for alternative parametrization,
#'   [gompertz_alpha_K()] for inverse function
#'
#' @examples
#' # Days needed to grow from one cell to 10 mm
#' time_gompertz_alpha_K(diam2cell(10), alpha = 0.02, K = 1e12)
#'
#' @export
time_gompertz_alpha_K <- function(x, alpha, K) {
  time_gompertz_alpha_beta(x, alpha, alpha / log(K))
}
