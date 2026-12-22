#' Gompertz SubModel with dormancy (alpha, K, tau parametrization)
#'
#' Gompertz growth model for PT or metastases with an initial dormancy period
#' during which no growth occurs.
#'
#' @param idx [numeric] Index of growth parameters alpha, K, and tau in the parameter vector
#'
#' @return [GrowthSubModel] A GrowthSubModel object representing gompertz tumor growth
#'   with dormancy (alpha, K, tau parametrization)
#'
#' @details
#' This model extends the standard Gompertz growth with a dormancy period tau.
#' The tumor remains at initial size during the dormancy period before resuming
#' Gompertz growth. Parameters:
#' - alpha: growth rate parameter
#' - K: carrying capacity (maximum tumor size)
#' - tau: dormancy duration
#'
#' @seealso [Growth_Gompertz_alpha_K()] for the model without dormancy,
#'   [MetaModel_Gompertz_dormancy_alpha_K_tau()], [PTModel_Gompertz_dormancy_alpha_K_tau()]
#'
#' @examples
#' # Create a Gompertz growth SubModel with dormancy
#' # Parameters alpha, K, tau will be at indices 1, 2, 3
#' growth <- Growth_Gompertz_dormancy_alpha_K_tau(idx = c(1, 2, 3))
#' growth
#'
#' @export
Growth_Gompertz_dormancy_alpha_K_tau <- function(idx) {
  .check_arg(idx, "numeric")
  .validate(idx, .validate_length, length = 3)

  self <- GrowthSubModel(
    name = "Gompertz growth with dormancy",
    parameters = ParameterObject(
      names = c("alpha", "K", "tau"),
      idx = idx,
      type = c(PARAM_TYPE_OWNED, PARAM_TYPE_OWNED, PARAM_TYPE_OWNED),
      status = c(PARAM_STATUS_OPTIM, PARAM_STATUS_FIXED, PARAM_STATUS_OPTIM)
    ),
    growth_f = ModelFunction(
      name = "Gompertz with dormancy, growth (alpha, K parametrization)",
      parameters_number = 3L,
      result_dim = 1L,
      extra_args = FALSE,
      f = FunctionImpl("growth_gompertz_dormancy_alpha_K_tau", "metamatsindiv", "C")
    ),
    time_f = ModelFunction(
      name = "Gompertz with dormancy, time to growth (alpha, K parametrization)",
      parameters_number = 3L,
      result_dim = 1L,
      extra_args = FALSE,
      f = FunctionImpl("time_gompertz_dormancy_alpha_K_tau", "metamatsindiv", "C")
    )
  )

  class(self) <- c(
    "Gompertz_dormancy_alpha_K_tau",
    "Gompertz_alpha_K",
    class(self)
  )
  return(self)
}


#' Gompertz metastasis growth model with dormancy (alpha, K, tau parametrization)
#'
#' @param idx [numeric] Index of growth parameters alpha, K, and tau in the parameter vector
#' @param type [character] Parameter type(s): "owned" or "shared". Either a vector of
#'   length matching number of parameters, or a single value applied to all parameters.
#'   Default: NULL (uses default types).
#' @param status [character] Parameter status(es): "fixed", "optim", "optim.log", etc.
#'   Either a vector of length matching number of parameters, or a single value applied
#'   to all parameters. Use NA for shared parameters. Default: NULL (uses default status).
#'
#' @return [GrowthMeta] A GrowthMeta object for metastases with gompertz growth and dormancy
#'
#' @seealso [Growth_Gompertz_dormancy_alpha_K_tau()], [PTModel_Gompertz_dormancy_alpha_K_tau()]
#'
#' @examples
#' # alpha and K shared with the primary tumor, tau owned by the metastases
#' MetaModel_Gompertz_dormancy_alpha_K_tau(
#'   idx = c(1, 2, 3), type = c("shared", "shared", "owned"), status = c(NA, NA, "optim")
#' )
#'
#' @export
MetaModel_Gompertz_dormancy_alpha_K_tau <- function(idx, type = NULL, status = NULL) {
  meta <- as.GrowthMeta(Growth_Gompertz_dormancy_alpha_K_tau(idx), indep_growth = TRUE)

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


#' Gompertz primary tumor growth model with dormancy (alpha, K, tau parametrization)
#'
#' @param idx [numeric] Index of growth parameters alpha, K, and tau in the parameter vector
#'
#' @return [GrowthPT] A GrowthPT object for primary tumor with gompertz growth and dormancy
#'
#' @seealso [Growth_Gompertz_dormancy_alpha_K_tau()], [MetaModel_Gompertz_dormancy_alpha_K_tau()]
#'
#' @examples
#' # alpha, K and tau at indices 1 to 3 of the parameter vector
#' PTModel_Gompertz_dormancy_alpha_K_tau(idx = c(1, 2, 3))
#'
#' @export
PTModel_Gompertz_dormancy_alpha_K_tau <- function(idx) {
  as.GrowthPT(Growth_Gompertz_dormancy_alpha_K_tau(idx), pt_dim = 1, pt_dimnames = "Vp")
}
