#' Constant dissemination SubModel
#'
#' Creates a dissemination model where the rate is constant regardless of tumor size.
#'
#' @param idx [numeric] Index of dissemination parameter d in the parameter vector
#'
#' @return [DissFunction] A DissFunction object representing constant dissemination
#'
#' @details
#' The dissemination rate is constant:
#' \deqn{d(V) = d}
#' where d is the constant dissemination factor. This model assumes metastatic
#' seeding occurs at a fixed rate independent of primary tumor size.
#'
#' @seealso [DissModel_Simple()] for proportional dissemination,
#'   [DissModel_Gamma()] for power-law dissemination
#'
#' @examples
#' # Create a constant dissemination model
#' diss <- DissModel_Constant(idx = 1)
#' diss
#'
#' # Compute constant dissemination rate (independent of tumor size)
#' rate <- diss_constant(x = 1e6, param = c(0.001))
#'
#' @export
DissModel_Constant <- function(idx) {
  .check_arg(idx, "numeric")
  .validate(idx, .validate_length)

  self <- DissFunction(
    name = "Constant dissemination",
    parameters = ParameterObject(
      names = c("d"),
      idx = idx,
      type = c(PARAM_TYPE_OWNED),
      status = c(PARAM_STATUS_OPTIM_LOG)
    ),
    f = ModelFunction(
      name = "Constant dissemination",
      parameters_number = 1L,
      result_dim = 1L,
      extra_args = FALSE,
      f = FunctionImpl("diss_constant", "metamatsindiv", "R")
    )
  )

  return(self)
}

#' Proportional dissemination SubModel
#'
#' Creates a dissemination model where the rate is proportional to tumor size.
#'
#' @param idx [numeric] Index of dissemination parameter mu in the parameter vector
#'
#' @return [DissFunction] A DissFunction object representing proportional dissemination
#'
#' @details
#' The dissemination rate is proportional to tumor volume:
#' \deqn{d(V) = \mu V}
#' where mu is the dissemination coefficient. This is the most commonly used
#' dissemination model, assuming that the rate of metastatic seeding scales
#' linearly with tumor size.
#'
#' @seealso [DissModel_Constant()] for constant dissemination,
#'   [DissModel_Gamma()] for power-law dissemination
#'
#' @examples
#' # Create a proportional dissemination model
#' diss <- DissModel_Simple(idx = 1)
#' diss
#'
#' @export
DissModel_Simple <- function(idx) {
  .check_arg(idx, "numeric")
  .validate(idx, .validate_length)

  self <- DissFunction(
    name = "Proportional dissemination",
    parameters = ParameterObject(
      names = c("mu"),
      idx = idx,
      type = c(PARAM_TYPE_OWNED),
      status = c(PARAM_STATUS_OPTIM_LOG)
    ),
    f = ModelFunction(
      name = "Proportional dissemination",
      parameters_number = 1L,
      result_dim = 1L,
      extra_args = FALSE,
      f = FunctionImpl("diss_proportional", "metamatsindiv", "C")
    )
  )

  return(self)
}

#' Power-law dissemination SubModel
#'
#' Creates a dissemination model where the rate follows a power law of tumor size.
#'
#' @param idx [numeric] Index of dissemination parameters mu and gamma in the parameter vector
#'
#' @return [DissFunction] A DissFunction object representing power-law dissemination
#'
#' @details
#' The dissemination rate follows a power law:
#' \deqn{d(V) = \mu V^\gamma}
#' where mu is the dissemination coefficient and gamma is the fractal dimension
#' exponent. When gamma = 1, this reduces to proportional dissemination.
#' When gamma = 2/3, dissemination is proportional to tumor surface area
#' (assuming spherical geometry).
#'
#' @seealso [DissModel_Constant()] for constant dissemination,
#'   [DissModel_Simple()] for proportional dissemination (gamma = 1)
#'
#' @examples
#' # Create a power-law dissemination model
#' diss <- DissModel_Gamma(idx = c(1, 2))
#' diss
#'
#' @export
DissModel_Gamma <- function(idx) {
  .check_arg(idx, "numeric")
  .validate(idx, .validate_length, length = 2)

  self <- DissFunction(
    name = "Power-law dissemination (V^gamma)",
    parameters = ParameterObject(
      names = c("mu", "gamma"),
      idx = idx,
      type = c(PARAM_TYPE_OWNED, PARAM_TYPE_OWNED),
      status = c(PARAM_STATUS_OPTIM_LOG, PARAM_STATUS_OPTIM)
    ),
    f = ModelFunction(
      name = "Power-law dissemination",
      parameters_number = 2L,
      result_dim = 1L,
      extra_args = FALSE,
      f = FunctionImpl("diss_gamma", "metamatsindiv", "C")
    )
  )

  return(self)
}


#' Constant dissemination function
#'
#' Computes the dissemination rate for constant dissemination model.
#'
#' @param x [numeric] Size of the primary tumor (unused in this model)
#' @param param [numeric] Parameter vector containing d (constant dissemination factor)
#' @param birth_time [numeric] Birth time(s) for clinical time computation (unused)
#' @param t_diag [numeric] Diagnosis time for clinical time computation (unused)
#'
#' @return [numeric] The constant dissemination rate d
#'
#' @details
#' Returns the constant dissemination rate regardless of tumor size:
#' \deqn{d(V) = d}
#'
#' The birth_time and t_diag parameters are not used but are present to maintain a
#' consistent interface with other model functions.
#'
#' @seealso [DissModel_Constant()] to create the corresponding SubModel
#'
#' @examples
#' # Same rate whatever the size of the primary tumor
#' diss_constant(c(1e6, 1e9), param = 0.01)
#'
#' @export
diss_constant <- function(x, param, birth_time = NA, t_diag = NA) {
  rep(param[1], length(x))
}
