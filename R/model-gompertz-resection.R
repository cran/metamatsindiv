#' Gompertz PT growth model with complete resection (alpha, K parametrization)
#'
#' Creates a GrowthPT object for Gompertz tumor growth where the primary tumor
#' is completely removed at the time of resection.
#'
#' @param idx [numeric] Index of growth parameters alpha, K, and t_resection
#'   in the parameter vector
#'
#' @return A new GrowthPT object representing Gompertz PT growth with resection
#'   (alpha, K parametrization)
#'
#' @details The tumor grows according to Gompertz dynamics until the resection
#' time, at which point its size becomes zero. This models surgical removal of
#' the primary tumor.
#'
#' @keywords internal
GrowthPT_gompertz_alpha_K_resection <- function(idx) {
  .check_arg(idx, "numeric")
  .validate(idx, .validate_length, length = 3)

  self <- GrowthSubModel(
    name = "Gompertz growth with resection",
    parameters = ParameterObject(
      names = c("alpha", "K", "t_resection"),
      idx = idx,
      type = c(PARAM_TYPE_OWNED, PARAM_TYPE_OWNED, PARAM_TYPE_OWNED),
      status = c(PARAM_STATUS_OPTIM, PARAM_STATUS_FIXED, PARAM_STATUS_FIXED)
    ),
    growth_f = ModelFunction(
      name = "Gompertz growth with resection (alpha, K parametrization)",
      parameters_number = 3L,
      result_dim = 1L,
      extra_args = FALSE,
      f = FunctionImpl("growth_gompertz_alpha_K_resection", "metamatsindiv", "C")
    ),
    time_f = ModelFunction(
      name = "Gompertz time to growth with resection (alpha, K parametrization)",
      parameters_number = 3L,
      result_dim = 1L,
      extra_args = FALSE,
      f = FunctionImpl("time_gompertz_alpha_K_resection", "metamatsindiv", "C")
    )
  )

  self <- as.GrowthPT(self)
  class(self) <- c("Gompertz_alpha_K", class(self))
  return(self)
}

#' Gompertz PT growth model with partial resection (alpha, K parametrization)
#'
#' Creates a GrowthPT object for Gompertz tumor growth where the primary tumor
#' is partially removed at the time of resection.
#'
#' @param idx [numeric] Index of growth parameters alpha, K, t_resection, and
#'   remaining_fraction in the parameter vector
#'
#' @return A new GrowthPT object representing Gompertz PT growth with partial
#'   resection (alpha, K parametrization)
#'
#' @details The tumor grows according to Gompertz dynamics until the resection
#' time, at which point its diameter is reduced by the remaining_fraction factor.
#' The remaining_fraction is the remaining fraction (e.g., 0.5 means diameter is
#' reduced to 50% of its value at resection). Volume is computed using
#' diam2cell(cell2diam(volume) * remaining_fraction). After the resection the
#' residual tumor keeps this volume and does not regrow. This models partial
#' surgical removal or debulking of the primary tumor.
#'
#' @keywords internal
GrowthPT_gompertz_alpha_K_partial_resection <- function(idx) {
  .check_arg(idx, "numeric")
  .validate(idx, .validate_length, length = 4)

  self <- GrowthSubModel(
    name = "Gompertz growth with partial resection",
    parameters = ParameterObject(
      names = c("alpha", "K", "t_resection", "remaining_fraction"),
      idx = idx,
      type = c(PARAM_TYPE_OWNED, PARAM_TYPE_OWNED, PARAM_TYPE_OWNED, PARAM_TYPE_OWNED),
      status = c(PARAM_STATUS_OPTIM, PARAM_STATUS_FIXED, PARAM_STATUS_FIXED, PARAM_STATUS_FIXED)
    ),
    growth_f = ModelFunction(
      name = "Gompertz growth with partial resection (alpha, K parametrization)",
      parameters_number = 4L,
      result_dim = 1L,
      extra_args = FALSE,
      f = FunctionImpl("growth_gompertz_alpha_K_partial_resection", "metamatsindiv", "C")
    ),
    time_f = ModelFunction(
      name = "Gompertz time to growth with partial resection (alpha, K parametrization)",
      parameters_number = 4L,
      result_dim = 1L,
      extra_args = FALSE,
      f = FunctionImpl("time_gompertz_alpha_K_partial_resection", "metamatsindiv", "C")
    )
  )

  self <- as.GrowthPT(self)
  class(self) <- c("Gompertz_alpha_K", class(self))
  return(self)
}
