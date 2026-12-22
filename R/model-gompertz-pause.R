#' Gompertz growth with a pause between two clinical times (alpha, K parametrization)
#'
#' Creates a GrowthSubModel for Gompertz growth whose clock stops between the
#' clinical times `pause_start` and `pause_end` (days from diagnosis), e.g. a
#' treatment that holds the growth of the metastases. A tumor born at
#' simulation time `birth_time` has, at age `x`, grown for `x` minus the part
#' of the pause it has gone through; the time to reach a size is lengthened by
#' the part of the pause after its birth when the size is reached after the
#' pause starts.
#'
#' @param idx \[numeric\] Index of the parameters alpha, K, pause_start and
#'   pause_end in the parameter vector
#'
#' @return \[GrowthSubModel\] Gompertz growth with a pause; alpha is optimized,
#'   K and the pause bounds are fixed.
#'
#' @details Clinical time is `birth_time + x - t_diag`. When `t_diag` is
#'   negative or `NA` (computing the age of the primary tumor at diagnosis)
#'   there is no pause, as for the resection growth functions. Typical use:
#'   metastasis growth, with alpha and K shared with the primary tumor.
#'
#' @examples
#' meta <- as.GrowthMeta(Growth_Gompertz_pause_alpha_K(c(1, 2, 5, 6)), indep_growth = TRUE)
#'
#' @export
Growth_Gompertz_pause_alpha_K <- function(idx) {
  .check_arg(idx, "numeric")
  .validate(idx, .validate_length, length = 4)

  self <- GrowthSubModel(
    name = "Gompertz growth with a pause",
    parameters = ParameterObject(
      names = c("alpha", "K", "pause_start", "pause_end"),
      idx = idx,
      type = c(PARAM_TYPE_OWNED, PARAM_TYPE_OWNED, PARAM_TYPE_OWNED, PARAM_TYPE_OWNED),
      status = c(PARAM_STATUS_OPTIM, PARAM_STATUS_FIXED, PARAM_STATUS_FIXED, PARAM_STATUS_FIXED)
    ),
    growth_f = ModelFunction(
      name = "Gompertz growth with a pause (alpha, K parametrization)",
      parameters_number = 4L,
      result_dim = 1L,
      extra_args = FALSE,
      f = FunctionImpl("growth_gompertz_alpha_K_pause", "metamatsindiv", "C")
    ),
    time_f = ModelFunction(
      name = "Gompertz time to growth with a pause (alpha, K parametrization)",
      parameters_number = 4L,
      result_dim = 1L,
      extra_args = FALSE,
      f = FunctionImpl("time_gompertz_alpha_K_pause", "metamatsindiv", "C")
    )
  )

  class(self) <- c("Gompertz_pause_alpha_K", "Gompertz_alpha_K", class(self))
  return(self)
}
