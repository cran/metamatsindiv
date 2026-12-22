#' Simulate patient data from a model
#'
#' Generates simulated tumor observation data from a configured ModelObject,
#' with optional observation error. This is useful for testing, validation,
#' and creating reproducible examples.
#'
#' @param object [ModelObject] A configured model with parameters set.
#'   The model must have primary tumor data attached (at least PT size at diagnosis).
#' @param nsim [integer] Number of simulations to generate. Currently only nsim=1
#'   is supported.
#' @param seed [integer] Random seed for reproducibility. If NULL, no seed is set.
#' @param t [numeric] Time point(s) at which to observe metastases (days from diagnosis).
#'   Can be a single value or vector for multiple observation times.
#' @param n_meta [integer] Number of metastases to sample. If NULL (default),
#'   uses all theoretical metastases from the model prediction.
#' @param error_sd [numeric] Standard deviation of the lognormal observation error.
#'   Set to 0 for no error. Default is 0.1 (10% coefficient of variation).
#' @param panel_width [numeric] Width of Simpson integration panels (days). Default is 80.
#' @param min_size [numeric] Minimum metastasis size in cells. Default is 1.
#' @param ... Additional arguments (ignored).
#'
#' @return A [DataIndiv] object containing simulated tumor data with columns:
#'   - `tumor_id`: 0 for primary tumor, positive integers for metastases
#'   - `time`: observation time in days (0 = diagnosis)
#'   - `value`: tumor size in cells (with observation error if error_sd > 0)
#'
#' @details
#' The simulation process:
#' 1. Uses the model's `meta_distrib()` to compute theoretical metastasis sizes at time t
#' 2. Samples `n_meta` metastases from this distribution (if specified)
#' 3. Applies lognormal observation error: `observed = true * exp(rnorm(0, error_sd))`
#' 4. Includes primary tumor size at diagnosis (t=0) and optionally at observation time
#'
#' The lognormal error model is realistic for imaging measurements where larger
#' tumors typically have larger absolute measurement error.
#'
#' @seealso [meta_distrib()] for computing theoretical metastasis distributions,
#'   [DataIndiv] for the data container class
#'
#' @examples
#' # Create a model with parameters
#' model <- Model_Gompertz(
#'   alpha = 0.003,
#'   mu = 5e-11,
#'   K = 1e12,
#'   data = DataIndiv(tumor_data = tibble::tibble(
#'     tumor_id = 0,
#'     time = 0,
#'     value = diam2cell(15)
#'   ))
#' )
#'
#' # Simulate data at 1 year with 5 metastases
#' simulated <- simulate(model, t = 365, n_meta = 5, seed = 123)
#' tibble::as_tibble(simulated)
#'
#' # Simulate with no observation error
#' simulated_exact <- simulate(model, t = 365, n_meta = 5, error_sd = 0, seed = 123)
#'
#' @importFrom stats simulate rnorm
#' @export
simulate.ModelObject <- function(object, nsim = 1, seed = NULL,
                                  t, n_meta = NULL, error_sd = 0.1,
                                  panel_width = 80, min_size = 1, ...) {


  # Validate inputs
  if (nsim != 1) {
    stop_unimplemented("Multiple simulations (nsim > 1)")
  }

  .check_arg(t, "numeric")
  if (any(t <= 0)) {
    stop_validation(
      arg = t,
      arg_name = "t",
      message = c(
        x = "t must be positive (time after diagnosis)",
        i = "Received t = {toString(t[t <= 0])}"
      ),
      call = sys.call()
    )
  }

  if (!is.null(n_meta)) {
    .check_arg(n_meta, "numeric")
    if (n_meta < 0 || n_meta != as.integer(n_meta)) {
      stop_validation(
        arg = n_meta,
        arg_name = "n_meta",
        message = c(
          x = "n_meta must be a non-negative integer",
          i = "Received n_meta = {n_meta}"
        ),
        call = sys.call()
      )
    }
    n_meta <- as.integer(n_meta)
  }

  .check_arg(error_sd, "numeric")
  if (error_sd < 0) {
    stop_validation(
      arg = error_sd,
      arg_name = "error_sd",
      message = c(
        x = "error_sd must be non-negative",
        i = "Received error_sd = {error_sd}"
      ),
      call = sys.call()
    )
  }

  # Set seed if provided
  if (!is.null(seed)) {
    set.seed(seed)
  }

  # Validate model has PT data
  .minimal_pt_data(object)

  # Get PT size at diagnosis
  pt_size_diag <- get_size_diag(object)

  # Initialize results
  tumor_ids <- 0L
  times <- 0
  values <- pt_size_diag

  # Process each observation time
  meta_id <- 1L
  for (obs_time in t) {
    # Get theoretical metastasis distribution
    meta_sizes <- meta_distrib(object, t = obs_time, panel_width = panel_width, min_size = min_size)

    # Sample if n_meta specified
    if (!is.null(n_meta)) {
      if (n_meta == 0) {
        meta_sizes <- numeric(0)
      } else if (length(meta_sizes) > 0) {
        # Sample with replacement if n_meta > available
        sample_idx <- sample(
          seq_along(meta_sizes),
          size = min(n_meta, length(meta_sizes)),
          replace = FALSE
        )
        meta_sizes <- meta_sizes[sample_idx]
      }
    }

    # Apply lognormal observation error
    if (error_sd > 0 && length(meta_sizes) > 0) {
      meta_sizes <- meta_sizes * exp(rnorm(length(meta_sizes), mean = 0, sd = error_sd))
    }

    # Add metastases to results
    if (length(meta_sizes) > 0) {
      tumor_ids <- c(tumor_ids, seq(meta_id, meta_id + length(meta_sizes) - 1L))
      times <- c(times, rep(obs_time, length(meta_sizes)))
      values <- c(values, meta_sizes)
      meta_id <- meta_id + length(meta_sizes)
    }
  }

  # Create DataIndiv object
  tumor_data <- tibble::tibble(
    tumor_id = tumor_ids,
    time = times,
    value = values
  )

  DataIndiv(tumor_data = tumor_data)
}
