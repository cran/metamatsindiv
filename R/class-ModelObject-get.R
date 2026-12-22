## Get indexes of parameters ----

#' @rdname get_idx_pt
#' @export
get_idx_pt.ModelObject <- function(self, ...) {
  self$pt_growth$parameters$idx
}

#' @rdname get_idx_meta
#' @export
get_idx_meta.ModelObject <- function(self, ...) {
  self$meta_growth$parameters$idx
}

#' @rdname get_idx_dissemination
#' @export
get_idx_dissemination.ModelObject <- function(self, ...) {
  self$dissemination$parameters$idx
}

#' @rdname get_idx_optim
#' @export
get_idx_optim.ModelObject <- function(self, ...) {

  idx_pt <- get_idx_optim(self$pt_growth)
  idx_meta <- get_idx_optim(self$meta_growth)
  idx_diss <- get_idx_optim(self$dissemination)

  unique(c(idx_pt, idx_meta, idx_diss))
}

#' @rdname get_idx_optim_log
#' @export
get_idx_optim_log.ModelObject <- function(self, ...) {

  idx_pt <- get_idx_optim_log(self$pt_growth)
  idx_meta <- get_idx_optim_log(self$meta_growth)
  idx_diss <- get_idx_optim_log(self$dissemination)

  unique(c(idx_pt, idx_meta, idx_diss))
}

#' @rdname get_idx_optim_logit
#' @export
get_idx_optim_logit.ModelObject <- function(self, ...) {

  idx_pt <- get_idx_optim_logit(self$pt_growth)
  idx_meta <- get_idx_optim_logit(self$meta_growth)
  idx_diss <- get_idx_optim_logit(self$dissemination)

  unique(c(idx_pt, idx_meta, idx_diss))
}

#' @rdname get_idx_optim_probit
#' @export
get_idx_optim_probit.ModelObject <- function(self, ...) {

  idx_pt <- get_idx_optim_probit(self$pt_growth)
  idx_meta <- get_idx_optim_probit(self$meta_growth)
  idx_diss <- get_idx_optim_probit(self$dissemination)

  unique(c(idx_pt, idx_meta, idx_diss))
}


## Get parameters' value ----

#' @rdname get_parameters
#' @export
get_parameters.ModelObject <- function(self, ...) {
  pt_params <- get_parameters(get_pt_model(self))
  meta_params <- get_parameters(get_meta_model(self))
  diss_params <- get_parameters(get_diss_model(self))

  list(pt_params, meta_params, diss_params)
}

#' @rdname get_param_names
#' @export
get_param_names.ModelObject <- function(self, ...) {
  # Names of the parameter vector, in its order; a parameter shared between
  # submodels (e.g. alpha by the PT and the metastases) appears once.
  idx <- unlist(purrr::map(get_parameters(self), get_param_idx))
  idx <- idx[!duplicated(idx)]

  names(idx)[order(idx)]
}

#' @rdname get_param_value
#' @export
get_param_value.ModelObject <- function(self, name, ...) {
  .check_arg(name, "character")
  .validate(name, .validate_length)

  # Build a combined lookup across all submodels
  pt_params <- self$pt_growth$parameters
  meta_params <- self$meta_growth$parameters
  diss_params <- self$dissemination$parameters

  # Search in each submodel
  if (name %in% pt_params$names) {
    idx <- pt_params$idx[name]
    return(self$parameters_value[idx])
  }

  if (name %in% meta_params$names) {
    idx <- meta_params$idx[name]
    return(self$parameters_value[idx])
  }

  if (name %in% diss_params$names) {
    idx <- diss_params$idx[name]
    return(self$parameters_value[idx])
  }

  # Parameter not found
  all_names <- unique(c(pt_params$names, meta_params$names, diss_params$names))
  stop_param_name_not_found(name, all_names)
}

#' Get primary tumor growth parameter values
#'
#' Returns the current values of primary tumor growth parameters.
#'
#' @param self [ModelObject] Model object
#'
#' @return [numeric] Named vector of primary tumor growth parameter values
#'
#' @seealso [get_param_growth_meta()], [get_param_dissemination()], [get_idx_pt()]
#'
#' @keywords internal
#' @export
get_param_growth_pt <- function(self) {
  .check_arg(self, "ModelObject")

  res <- self$parameters_value[get_idx_pt(self)]
  names(res) <- self$pt_growth$parameters$names

  return(res)
}

#' Get metastasis growth parameter values
#'
#' Returns the current values of metastasis growth parameters.
#'
#' @param self [ModelObject] Model object
#'
#' @return [numeric] Named vector of metastasis growth parameter values
#'
#' @seealso [get_param_growth_pt()], [get_param_dissemination()], [get_idx_meta()]
#'
#' @keywords internal
#' @export
get_param_growth_meta <- function(self) {
  .check_arg(self, "ModelObject")

  res <- self$parameters_value[get_idx_meta(self)]
  names(res) <- self$meta_growth$parameters$names

  return(res)
}

#' Get dissemination parameter values
#'
#' Returns the current values of dissemination parameters.
#'
#' @param self [ModelObject] Model object
#'
#' @return [numeric] Named vector of dissemination parameter values
#'
#' @seealso [get_param_growth_pt()], [get_param_growth_meta()], [get_idx_dissemination()]
#'
#' @keywords internal
#' @export
get_param_dissemination <- function(self) {
  .check_arg(self, "ModelObject")

  res <- self$parameters_value[get_idx_dissemination(self)]
  names(res) <- self$dissemination$parameters$names

  return(res)
}

#' @rdname get_param_optim
#'
#' @param self [ModelObject] Model object
#' @param optim_transform [logical] If TRUE, applies transformation to parameters:
#'   log for log-optimized, logit/probit for logit/probit-optimized (default FALSE)
#'
#' @return [numeric] Vector of optimizable parameter values. If optim_transform
#'   is TRUE, parameters are returned on their transformed scale.
#'
#' @export
get_param_optim.ModelObject <- function(self, optim_transform = FALSE, ...) {
  .check_arg(optim_transform, "logical")
  .validate(optim_transform, .validate_length)

  param <- self$parameters_value

  if(optim_transform) {
    # Log transform
    idx_log <- get_idx_optim_log(self)
    param[idx_log] <- log(param[idx_log])

    # Logit transform
    idx_logit <- get_idx_optim_logit(self)
    if (length(idx_logit) > 0) {
      bounds <- get_param_bounds(self, optim_transform = FALSE)
      for (idx in idx_logit) {
        lb <- bounds$lower[as.character(idx)]
        ub <- bounds$upper[as.character(idx)]
        param[idx] <- .logit_transform(param[idx], lb, ub)
      }
    }

    # Probit transform
    idx_probit <- get_idx_optim_probit(self)
    if (length(idx_probit) > 0) {
      bounds <- get_param_bounds(self, optim_transform = FALSE)
      for (idx in idx_probit) {
        lb <- bounds$lower[as.character(idx)]
        ub <- bounds$upper[as.character(idx)]
        param[idx] <- .probit_transform(param[idx], lb, ub)
      }
    }
  }

  return(param[get_idx_optim(self)])
}

#' @rdname get_param_bounds
#' @export
get_param_bounds.ModelObject <- function(self, optim_transform = FALSE, ...) {
  .check_arg(optim_transform, "logical")
  .validate(optim_transform, .validate_length)

  idx <- get_idx_optim(self)

  b_growth_pt <- get_param_bounds(self$pt_growth, optim_transform)
  b_growth_meta <- get_param_bounds(self$meta_growth, optim_transform)
  b_diss <- get_param_bounds(self$dissemination, optim_transform)

  b_idx <- c(b_growth_pt$idx, b_growth_meta$idx, b_diss$idx)
  b_lower <- c(b_growth_pt$lower, b_growth_meta$lower, b_diss$lower)
  names(b_lower) <- b_idx
  b_upper <- c(b_growth_pt$upper, b_growth_meta$upper, b_diss$upper)
  names(b_upper) <- b_idx

  table_idx <- table(b_idx)
  table_idx <- table_idx[table_idx > 1]
  if(length(table_idx) >= 1) {
    stop_param_multiple_bounds(names(table_idx))
  }

  list(
    lower = b_lower[as.character(idx)],
    upper = b_upper[as.character(idx)], 
    idx = idx
  )
}



## Get data related values ----
#' @export
get_size_diag.ModelObject <- function(self, ...) {
  res <- self %>%
    get_data_tumor() %>% 
    dplyr::filter(.data[["tumor_id"]] == 0, .data[["time"]] == 0) %>%
      dplyr::pull(.data[["value"]])
  
  if(length(res) != 1 || !is.numeric(res) || res <= 0) {
    stop_data_size_diag_error()
  }

  res
}

#' @export
get_t_diag.ModelObject <- function(self, ...) {
  # t_diag = -1 is a sentinel value to break circular dependency
  # (this function computes t_diag, so we can't pass it to time_to_growth)
  time_to_growth(self, get_size_diag(self), birth_time = 0, t_diag = -1, type = "PT")
}


## Get data  ----
#' @export
get_data.ModelObject <- function(self, ...) {
  self$data
}

#' @export
get_data_tumor.ModelObject <- function(self, ...) {
  get_data_tumor(self$data)
}

#' @export
get_data_tte.ModelObject <- function(self, ...) {
  get_data_tte(self$data)
}

#' @export
.minimal_tumor_data.ModelObject <- function(self, ...) {
  .minimal_tumor_data(self$data)
}

#' @export
.minimal_pt_data.ModelObject <- function(self, ...) {
  .minimal_pt_data(self$data)
}


## Get submodels ----

#' @rdname get_pt_model
#' @export
get_pt_model.ModelObject <- function(self, ...) {
  self$pt_growth
}

#' @rdname get_meta_model
#' @export
get_meta_model.ModelObject <- function(self, ...) {
  self$meta_growth
}

#' @rdname get_diss_model
#' @export
get_diss_model.ModelObject <- function(self, ...) {
  self$dissemination
}


## Feature checks ----

#' @rdname supports_direct_integration
#' @export
supports_direct_integration.ModelObject <- function(self, ...) {
  pt_model <- get_pt_model(self)
  meta_model <- get_meta_model(self)
  diss_f <- .get_diss_f(get_diss_model(self))

  !(.get_pt_dim(pt_model) > 1 ||
    .is_ode(pt_model) ||
    .is_ode(meta_model) ||
    .has_extra_args(diss_f))
}


## Metastasis count computation ----

#' @rdname compute_metastasis_count
#' @export
compute_metastasis_count.ModelObject <- function(self, time_grid, panel_width = 80, ...) {
  .check_arg(time_grid, "numeric")
  .check_arg(panel_width, "numeric")
  .validate(panel_width, .validate_length)

  if (!supports_direct_integration(self)) {
    unimplemented("ODE model")
  }

  # t_max must be in simulation time (clinical time + t_diag)
  t_diag <- get_t_diag(self)
  backend <- .model_backend(self, panel_width, t_max = t_diag + max(time_grid) + panel_width)

  compute_N(backend, time_grid)
}

#' Build the C++ integration backend of a ModelObject
#'
#' @param self [ModelObject] Model object
#' @param panel_width [numeric] Simpson panel width (days)
#' @param t_max [numeric] End of the integration window, in simulation time
#'
#' @return [MetamatsBackend]
#' @keywords internal
.model_backend <- function(self, panel_width, t_max) {
  # 0-based indices for C++. v_diag is passed to C++, which computes t_diag
  # internally.
  MetamatsBackend(
    pt_growth = get_pt_model(self),
    meta_growth = get_meta_model(self),
    dissemination = get_diss_model(self),
    params = self$parameters_value,
    pt_idx = as.integer(get_idx_pt(self) - 1L),
    meta_idx = as.integer(get_idx_meta(self) - 1L),
    diss_idx = as.integer(get_idx_dissemination(self) - 1L),
    v_diag = get_size_diag(self),
    panel_width = panel_width,
    t_max = t_max
  )
}