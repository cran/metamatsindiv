# Collection of predefined complete models

#' Gompertz model with proportional dissemination
#'
#' Creates a complete model with Gompertz growth for both primary tumor and
#' metastases, and proportional dissemination.
#'
#' @param alpha [numeric] Initial value of the growth rate parameter alpha
#' @param mu [numeric] Initial value of the dissemination parameter mu
#' @param K [numeric] Value of the carrying capacity K (fixed parameter)
#' @param name [character] Name of the model (used for plotting)
#' @param data [DataIndiv] Data for the model, can be NULL
#' @param options [Option] Options for the model
#'
#' @return [ModelObject] A complete model with Gompertz growth and proportional dissemination
#'
#' @details
#' This is a basic model combining:
#' - Primary tumor: Gompertz growth (alpha, K parametrization)
#' - Metastases: Gompertz growth with same parameters as PT (shared alpha, K)
#' - Dissemination: Proportional to tumor size (d = mu * V)
#'
#' Only alpha and mu are optimized; K is fixed.
#'
#' @seealso [Model_Gompertz_dormancy()] for model with dormancy,
#'   [Model_Exponential()] for exponential growth model
#'
#' @examples
#' # Create data with primary tumor size at diagnosis
#' data <- DataIndiv(tumor_data = tibble::tibble(
#'   tumor_id = 0, time = 0, value = diam2cell(15)  # 15mm tumor
#' ))
#'
#' # Create model
#' model <- Model_Gompertz(alpha = 0.003, mu = 5e-11, K = 1e12, data = data)
#' print(model)
#' plot(model)
#'
#' @export
Model_Gompertz <- function(alpha, mu, K = 1e12, data = NULL, name = "Gompertz model with proportional dissemination", options = Option()) {
  .check_arg(alpha, "numeric")
  .validate(alpha, .validate_length)

  .check_arg(mu, "numeric")
  .validate(mu, .validate_length)

  .check_arg(K, "numeric")
  .validate(K, .validate_length)

  .check_arg(data, "DataIndiv", null = TRUE)
  .check_arg(options, "Option", null = TRUE)


  initial_param <- c(alpha, K, mu)

  growth_model_meta <- Growth_Gompertz_alpha_K(c(1, 2))
  growth_model_meta$parameters$type <- c(PARAM_TYPE_SHARED, PARAM_TYPE_SHARED)
  growth_model_meta$parameters$status <- c(NA, NA)

  self <- ModelObject(
    name = name,
    pt_growth = PTModel_Gompertz_alpha_K(c(1, 2)),
    meta_growth = as.GrowthMeta(growth_model_meta, indep_growth = TRUE),
    dissemination = DissModel_Simple(3),
    initial_param = initial_param,
    data,
    options
  )

  return(self)
}


#' Gompertz model with dormancy and power-law dissemination
#'
#' Creates a complete model with Gompertz growth with dormancy for metastases
#' and power-law dissemination.
#'
#' @param alpha [numeric] Initial value of the growth rate parameter alpha
#' @param mu [numeric] Initial value of the dissemination coefficient mu
#' @param tau [numeric] Initial value of the dormancy duration tau
#' @param gamma [numeric] Initial value of the fractal dimension exponent gamma
#' @param K [numeric] Value of the carrying capacity K (fixed parameter)
#' @param name [character] Name of the model (used for plotting)
#' @param data [DataIndiv] Data for the model, can be NULL
#' @param options [Option] Options for the model
#'
#' @return [ModelObject] A complete model with Gompertz growth, dormancy, and power-law dissemination
#'
#' @details
#' This model combines:
#' - Primary tumor: Gompertz growth (alpha, K parametrization)
#' - Metastases: Gompertz growth with dormancy (alpha shared with PT, plus tau)
#' - Dissemination: Power-law (d = mu * V^gamma)
#'
#' Optimized parameters: alpha, tau, mu, gamma. K is fixed.
#'
#' @seealso [Model_Gompertz()] for simpler model without dormancy,
#'   [Model_Gompertz_resection()] for model with PT resection
#'
#' @examples
#' # Create data with primary tumor size
#' data <- DataIndiv(tumor_data = tibble::tibble(
#'   tumor_id = 0, time = 0, value = diam2cell(15)
#' ))
#'
#' # Create model with dormancy
#' model <- Model_Gompertz_dormancy(
#'   alpha = 0.003, mu = 1e-11, tau = 100, gamma = 0.67,
#'   K = 1e12, data = data
#' )
#' print(model)
#'
#' @export
Model_Gompertz_dormancy <- function(alpha, mu, tau, gamma, K = 1e12, name = "Gompertz model with dormancy and power-law dissemination", data = NULL, options = Option()) {
  .check_arg(alpha, "numeric")
  .validate(alpha, .validate_length)

  .check_arg(mu, "numeric")
  .validate(mu, .validate_length)

  .check_arg(tau, "numeric")
  .validate(tau, .validate_length)

  .check_arg(gamma, "numeric")
  .validate(gamma, .validate_length)

  .check_arg(K, "numeric")
  .validate(K, .validate_length)

  .check_arg(data, "DataIndiv", null = TRUE)
  .check_arg(options, "Option", null = TRUE)


  initial_param <- c(alpha, K, tau, mu, gamma)

  growth_model_meta <- Growth_Gompertz_dormancy_alpha_K_tau(c(1, 2, 3))
  growth_model_meta$parameters$type["alpha"] <- PARAM_TYPE_SHARED
  growth_model_meta$parameters$status["alpha"] <- NA
  growth_model_meta$parameters$type["K"] <- PARAM_TYPE_SHARED
  growth_model_meta$parameters$status["K"] <- NA

  self <- ModelObject(
    name = name,
    pt_growth = PTModel_Gompertz_alpha_K(c(1, 2)),
    meta_growth = as.GrowthMeta(growth_model_meta, indep_growth = TRUE),
    dissemination = DissModel_Gamma(c(4, 5)),
    initial_param = initial_param,
    data,
    options
  )

  return(self)
}

#' Gompertz model with power-law dissemination
#'
#' Creates a model with Gompertz growth for the primary tumor and the
#' metastases (alpha and K shared) and power-law dissemination, with optional
#' treatment effects after diagnosis: a resection of the primary tumor that
#' stops (or reduces) the seeding, and a pause of the metastatic growth.
#'
#' @param alpha [numeric] Initial value of the growth rate parameter alpha
#' @param mu [numeric] Initial value of the dissemination coefficient mu
#' @param gamma [numeric] Initial value of the fractal dimension exponent gamma
#' @param K [numeric] Value of the carrying capacity K (fixed parameter)
#' @param t_resection [numeric] Clinical time (days from diagnosis) of the
#'   resection of the primary tumor, which stops seeding then; metastases
#'   already seeded keep growing. `NULL` (default): no resection, the primary
#'   tumor seeds until the end of the simulation. A fixed parameter.
#' @param remaining_fraction [numeric] Partial resection: fraction of the
#'   primary tumor *diameter* left at `t_resection`, in \[0, 1\]; the residual
#'   tumor keeps this size and keeps seeding (1: the primary tumor is not
#'   reduced but stops growing). `NULL` (default): complete
#'   resection. A number (even 0) gives a partial-resection model, whose
#'   `remaining_fraction` can be changed later with [set_param()]. Needs
#'   `t_resection`. A fixed parameter.
#' @param meta_pause [numeric] Optional `c(start, end)`, clinical times
#'   (days from diagnosis) during which the metastases do not grow (e.g. a
#'   treatment), see [Growth_Gompertz_pause_alpha_K()]. `NULL` (default): no
#'   pause. Fixed parameters.
#' @param name [character] Name of the model (used for plotting); default
#'   built from the options.
#' @param data [DataIndiv] Data for the model, can be NULL
#' @param options [Option] Model options
#'
#' @return [ModelObject] A model with Gompertz growth and power-law
#'   dissemination; with a resection, also of class
#'   `Model_gompertz_alpha_K_resection` (and
#'   `Model_gompertz_alpha_K_partial_resection` for a partial one).
#'
#' @details
#' This model combines:
#' - Primary tumor: Gompertz growth (alpha, K), optionally resected
#'   completely or partially at `t_resection`
#' - Metastases: Gompertz growth (alpha and K shared with the PT), optionally
#'   paused during `meta_pause`
#' - Dissemination: Power-law (d = mu * V^gamma)
#'
#' Parameter vector: `alpha, K`, then `t_resection` and `remaining_fraction`
#' (partial resection) when there is a resection, then `mu, gamma`, then
#' `pause_start, pause_end` when there is a pause. Optimized parameters:
#' alpha, mu, gamma.
#'
#' @seealso [Model_Gompertz_resection()] and
#'   [Model_Gompertz_partial_resection()], shortcuts for a resection at
#'   diagnosis; [Model_Gompertz()] for proportional dissemination
#'
#' @examples
#' # Seeding stopped at diagnosis, metastases paused for the first 130 days
#' model <- Model_Gompertz_power_law(
#'   alpha = 0.02, mu = 1e-8, gamma = 1,
#'   t_resection = 0, meta_pause = c(0, 130)
#' )
#'
#' @export
Model_Gompertz_power_law <- function(alpha, mu, gamma, K = 1e12, t_resection = NULL, remaining_fraction = NULL,
                                     meta_pause = NULL, name = NULL, data = NULL, options = Option()) {
  .check_arg(alpha, "numeric")
  .validate(alpha, .validate_length)

  .check_arg(mu, "numeric")
  .validate(mu, .validate_length)

  .check_arg(gamma, "numeric")
  .validate(gamma, .validate_length)

  .check_arg(K, "numeric")
  .validate(K, .validate_length)

  .check_arg(t_resection, "numeric", null = TRUE)
  if (!is.null(t_resection)) {
    .validate(t_resection, .validate_length)
    if (t_resection < 0) cli::cli_abort("{.arg t_resection} must be >= 0 (clinical time, days from diagnosis)")
  }

  .check_arg(remaining_fraction, "numeric", null = TRUE)
  partial <- !is.null(remaining_fraction)
  if (partial) {
    .validate(remaining_fraction, .validate_length)
    if (is.null(t_resection)) cli::cli_abort("{.arg remaining_fraction} needs {.arg t_resection}")
    if (remaining_fraction < 0 || remaining_fraction > 1) cli::cli_abort("{.arg remaining_fraction} must be in [0, 1]")
  }

  .check_arg(meta_pause, "numeric", null = TRUE)
  if (!is.null(meta_pause)) {
    .validate(meta_pause, .validate_length, length = 2)
    if (meta_pause[1] > meta_pause[2]) cli::cli_abort("{.arg meta_pause} must be {.code c(start, end)} with start <= end")
  }

  .check_arg(name, "character", null = TRUE)
  .check_arg(data, "DataIndiv", null = TRUE)
  .check_arg(options, "Option", null = TRUE)

  # The resection growth functions are C-callable, so the population backend
  # can use them too.
  if (is.null(t_resection)) {
    initial_param <- c(alpha, K)
    pt_growth <- PTModel_Gompertz_alpha_K(c(1, 2))
  } else if (partial) {
    initial_param <- c(alpha, K, t_resection, remaining_fraction)
    pt_growth <- GrowthPT_gompertz_alpha_K_partial_resection(c(1, 2, 3, 4))
  } else {
    initial_param <- c(alpha, K, t_resection)
    pt_growth <- GrowthPT_gompertz_alpha_K_resection(c(1, 2, 3))
  }

  idx_diss <- length(initial_param) + c(1, 2)
  initial_param <- c(initial_param, mu, gamma)

  if (is.null(meta_pause)) {
    growth_model_meta <- Growth_Gompertz_alpha_K(c(1, 2))
  } else {
    idx_pause <- length(initial_param) + c(1, 2)
    initial_param <- c(initial_param, meta_pause)
    growth_model_meta <- Growth_Gompertz_pause_alpha_K(c(1, 2, idx_pause))
  }
  growth_model_meta$parameters$type[c("alpha", "K")] <- PARAM_TYPE_SHARED
  growth_model_meta$parameters$status[c("alpha", "K")] <- NA

  if (is.null(name)) {
    name <- paste0(
      "Gompertz model with power-law dissemination",
      if (is.null(t_resection)) "" else if (partial) ", partial PT resection" else ", PT resection",
      if (is.null(meta_pause)) "" else ", metastasis pause"
    )
  }

  self <- ModelObject(
    name = name,
    pt_growth = pt_growth,
    meta_growth = as.GrowthMeta(growth_model_meta, indep_growth = TRUE),
    dissemination = DissModel_Gamma(idx_diss),
    initial_param = initial_param,
    data,
    options
  )

  if (!is.null(t_resection)) {
    class(self) <- c(if (partial) "Model_gompertz_alpha_K_partial_resection", "Model_gompertz_alpha_K_resection", class(self))
  }

  return(self)
}

#' Gompertz model with primary tumor resection
#'
#' Creates a model where the primary tumor is completely removed at diagnosis.
#' Shortcut for [Model_Gompertz_power_law()] with `t_resection = 0`, with
#' data required.
#'
#' @param alpha [numeric] Initial value of the growth rate parameter alpha
#' @param mu [numeric] Initial value of the dissemination coefficient mu
#' @param gamma [numeric] Initial value of the fractal dimension exponent gamma
#' @param K [numeric] Value of the carrying capacity K (fixed parameter)
#' @param name [character] Name of the model (used for plotting)
#' @param data [DataIndiv] Data for the model (required, must include PT data)
#' @param options [Option] Model options
#'
#' @return [ModelObject] A model with Gompertz growth and complete PT resection at diagnosis
#'
#' @details
#' This model combines:
#' - Primary tumor: Gompertz growth, removed completely at time of diagnosis
#' - Metastases: Gompertz growth (alpha shared with PT pre-resection)
#' - Dissemination: Power-law (d = mu * V^gamma)
#'
#' Parameter vector: `alpha, K, t_resection, mu, gamma`. The resection time
#' is clinical time 0, i.e. the diagnosis time from data.
#' Data must include primary tumor information.
#'
#' @seealso [Model_Gompertz_partial_resection()] for partial resection,
#'   [Model_Gompertz_power_law()] for other resection times and a pause of
#'   the metastases, [Model_Gompertz_dormancy()] for model without resection
#'
#' @examples
#' # Primary tumor of breast_simple removed at diagnosis
#' model <- Model_Gompertz_resection(alpha = 0.02, mu = 1e-8, gamma = 0.67, data = breast_simple)
#' model
#'
#' @export
Model_Gompertz_resection <- function(alpha, mu, gamma, K = 1e12, name = "Gompertz model with PT resection and power-law dissemination", data = NULL, options = Option()) {
  .check_arg(data, "DataIndiv")
  .minimal_pt_data(data)

  Model_Gompertz_power_law(alpha, mu, gamma, K = K, t_resection = 0, name = name, data = data, options = options)
}


#' Gompertz model with partial primary tumor resection
#'
#' Creates a model where the primary tumor is partially removed at diagnosis.
#' Shortcut for [Model_Gompertz_power_law()] with `t_resection = 0` and a
#' `remaining_fraction`, with data required.
#'
#' @param alpha [numeric] Initial value of the growth rate parameter alpha
#' @param mu [numeric] Initial value of the dissemination coefficient mu
#' @param gamma [numeric] Initial value of the fractal dimension exponent gamma
#' @param remaining_fraction [numeric] Remaining fraction of tumor diameter after resection, in \[0, 1\] (1: not reduced, the tumor stops growing).
#'   Default `0` (complete resection). It is an initial value: set it for each patient (e.g. from the measured pre- and post-resection tumor sizes) with [set_param()] before fitting.
#' @param K [numeric] Value of the carrying capacity K (fixed parameter)
#' @param name [character] Name of the model (used for plotting)
#' @param data [DataIndiv] Data for the model (required, must include PT data)
#' @param options [Option] Model options
#'
#' @return [ModelObject] A model with Gompertz growth and partial PT resection at diagnosis
#'
#' @details
#' This model combines:
#' - Primary tumor: Gompertz growth, partially removed at time of diagnosis
#' - Metastases: Gompertz growth (alpha shared with PT)
#' - Dissemination: Power-law (d = mu * V^gamma)
#'
#' At resection, the tumor diameter is multiplied by `remaining_fraction`
#' (`remaining_fraction = 0.5` leaves 12.5 % of the volume); the residual
#' tumor then keeps the constant size
#' diam2cell(cell2diam(V_resection) * remaining_fraction) and does not regrow,
#' so it keeps seeding metastases at the constant rate mu * V_res^gamma.
#' Parameter vector: `alpha, K, t_resection, remaining_fraction, mu, gamma`.
#' Data must include primary tumor information.
#'
#' @seealso [Model_Gompertz_resection()] for complete resection,
#'   [Model_Gompertz_power_law()] for other resection times and a pause of
#'   the metastases, [Model_Gompertz_dormancy()] for model without resection
#'
#' @examples
#' # Half of the tumor diameter left after resection at diagnosis
#' model <- Model_Gompertz_partial_resection(
#'   alpha = 0.02, mu = 1e-8, gamma = 0.67, remaining_fraction = 0.5, data = breast_simple
#' )
#' model
#'
#' @export
Model_Gompertz_partial_resection <- function(alpha, mu, gamma, remaining_fraction = 0, K = 1e12, name = "Gompertz model with partial PT resection and power-law dissemination", data = NULL, options = Option()) {
  .check_arg(data, "DataIndiv")
  .minimal_pt_data(data)

  Model_Gompertz_power_law(alpha, mu, gamma, K = K, t_resection = 0, remaining_fraction = remaining_fraction,
                           name = name, data = data, options = options)
}

#' Exponential growth model with proportional dissemination
#'
#' Creates a complete model with exponential growth for both primary tumor and
#' metastases, and proportional dissemination.
#'
#' @param V0 [numeric] Initial tumor size (number of cells)
#' @param alpha [numeric] Growth rate parameter
#' @param mu [numeric] Dissemination coefficient
#' @param data [DataIndiv] Data for the model, can be NULL
#' @param name [character] Name of the model (used for plotting)
#' @param options [Option] Model options
#'
#' @return [ModelObject] A complete model with exponential growth and proportional dissemination
#'
#' @details
#' This model combines:
#' - Primary tumor: Exponential growth (V0, alpha parametrization)
#' - Metastases: Exponential growth (V0, alpha shared with PT)
#' - Dissemination: Proportional to tumor size (d = mu * V)
#'
#' All three parameters (V0, alpha, mu) are optimized.
#'
#' @seealso [Model_Gompertz()] for Gompertz growth model,
#'   [Growth_Exponential()] for exponential growth SubModel
#'
#' @examples
#' # Create data with primary tumor size
#' data <- DataIndiv(tumor_data = tibble::tibble(
#'   tumor_id = 0, time = 0, value = 1e6  # 1 million cells
#' ))
#'
#' # Create exponential model
#' model <- Model_Exponential(V0 = 1, alpha = 0.01, mu = 1e-11, data = data)
#' print(model)
#'
#' @export
Model_Exponential <- function(V0, alpha, mu, data = NULL, name = "Exponential model", options = Option()) {
  .check_arg(V0, "numeric")
  .validate(V0, .validate_length)


  .check_arg(alpha, "numeric")
  .validate(alpha, .validate_length)

  .check_arg(mu, "numeric")
  .validate(mu, .validate_length)

  .check_arg(data, "DataIndiv", null = TRUE)
  .check_arg(options, "Option", null = TRUE)


  initial_param <- c(V0, alpha, mu)

  growth_model_meta <- MetaModel_Exponential(c(1, 2))
  growth_model_meta$parameters$type <- c(PARAM_TYPE_SHARED, PARAM_TYPE_SHARED)
  growth_model_meta$parameters$status <- c(NA, NA)

  self <- ModelObject(
    name = name,
    pt_growth = PTModel_Exponential(c(1, 2)),
    meta_growth = growth_model_meta,
    dissemination = DissModel_Simple(3),
    initial_param = initial_param,
    data,
    options
  )

  return(self)
}
