#' @rdname set_param
#'
#' @param self [ModelObject] Model object
#' @param pt [numeric] Named vector of primary tumor growth parameter values to set
#' @param meta [numeric] Named vector of metastasis growth parameter values to set
#' @param dissemination [numeric] Named vector of dissemination parameter values to set
#'
#' @return [ModelObject] Updated model object with new parameter values
#'
#' @export
set_param.ModelObject <- function(self, pt, meta, dissemination, ...) {
  if (rlang::is_missing(pt) & rlang::is_missing(meta) & rlang::is_missing(dissemination)) {
    stop_api_missing_submodel_arg()
  }

  if (!rlang::is_missing(pt)) {
    .check_arg(pt, "numeric")
    pt_param <- get_parameters(get_parameters(self$pt_growth), type = PARAM_TYPE_OWNED)
    incorrect_idx <- which(!names(pt) %in% pt_param)
    if(length(incorrect_idx) > 0) {
      stop_api_param_not_modifiable(names(pt)[incorrect_idx], "pt growth", pt_param)
    }

    idx_pt <- get_param_idx(get_parameters(self$pt_growth))[names(pt)]

    self$parameters_value[idx_pt] <- pt
  }

  if (!rlang::is_missing(meta)) {
    .check_arg(meta, "numeric")
    meta_param <- get_parameters(get_parameters(self$meta_growth), type = PARAM_TYPE_OWNED)
    incorrect_idx <- which(!names(meta) %in% meta_param)
    if(length(incorrect_idx) > 0) {
      stop_api_param_not_modifiable(names(meta)[incorrect_idx], "meta growth", meta_param)
    }

    idx_meta <- get_param_idx(get_parameters(self$meta_growth))[names(meta)]

    self$parameters_value[idx_meta] <- meta
  }

  if (!rlang::is_missing(dissemination)) {
    .check_arg(dissemination, "numeric")
    dissemination_param <- get_parameters(get_parameters(self$dissemination), type = PARAM_TYPE_OWNED)
    incorrect_idx <- which(!names(dissemination) %in% dissemination_param)
    if(length(incorrect_idx) > 0) {
      stop_api_param_not_modifiable(names(dissemination)[incorrect_idx], "dissemination", dissemination_param)
    }

    idx_dissemination <- get_param_idx(get_parameters(self$dissemination))[names(dissemination)]

    self$parameters_value[idx_dissemination] <- dissemination
  }

  check_parameters_inbounds(self)
  return(self)
}


#' @export
set_param_optim.ModelObject <- function(self, pt, meta, dissemination, ...) {
  if (rlang::is_missing(pt) & rlang::is_missing(meta) & rlang::is_missing(dissemination)) {
    stop_api_missing_submodel_arg()
  }

  if (!rlang::is_missing(pt)) {
    pt <- as.list(pt)
    pt_args <- rlist::list.prepend(pt, self$pt_growth)
    self$pt_growth <- do.call(set_param_optim, pt_args)
  }

  if (!rlang::is_missing(meta)) {
    meta <- as.list(meta)
    meta_args <- rlist::list.prepend(meta, self$meta_growth)
    self$meta_growth <- do.call(set_param_optim, meta_args)
  }

  if (!rlang::is_missing(dissemination)) {
    dissemination <- as.list(dissemination)
    diss_args <- rlist::list.prepend(dissemination, self$dissemination)
    self$dissemination <- do.call(set_param_optim, diss_args)
  }

  return(self)
}

#' @rdname dot-set_param_value
#' @export
.set_param_value.ModelObject <- function(self, param, ...) {
  .check_arg(param, "numeric")
  .validate(param, .validate_length, length = length(self$parameters_value))

  self$parameters_value <- param
  check_parameters_inbounds(self)

  return(self)
}

#' @rdname dot-set_param_optim_value
#'
#' @param self [ModelObject] Model object
#' @param param [numeric] New parameter values for optimizable parameters
#' @param optim_untransform [logical] If TRUE, applies inverse transformation:
#'   exp for log-optimized, inv_logit/inv_probit for logit/probit-optimized (default TRUE)
#' @param .check_values [logical] If TRUE, validates parameter bounds after setting (default TRUE)
#'
#' @return [ModelObject] Updated model object with new optimized parameter values
#'
#' @export
.set_param_optim_value.ModelObject <- function(self, param, optim_untransform = TRUE, .check_values = TRUE, ...) {
  .check_arg(param, "numeric")
  idx_optim <- get_idx_optim(self)
  .validate(param, .validate_length, length = length(idx_optim))

  .check_arg(optim_untransform, "logical")
  .validate(optim_untransform, .validate_length)

  self$parameters_value[idx_optim] <- param

  if(optim_untransform) {
    # Inverse log transform
    idx_log <- get_idx_optim_log(self)
    self$parameters_value[idx_log] <- exp(self$parameters_value[idx_log])

    # Inverse logit transform
    idx_logit <- get_idx_optim_logit(self)
    if (length(idx_logit) > 0) {
      bounds <- get_param_bounds(self, optim_transform = FALSE)
      for (idx in idx_logit) {
        lb <- bounds$lower[as.character(idx)]
        ub <- bounds$upper[as.character(idx)]
        self$parameters_value[idx] <- .inv_logit_transform(self$parameters_value[idx], lb, ub)
      }
    }

    # Inverse probit transform
    idx_probit <- get_idx_optim_probit(self)
    if (length(idx_probit) > 0) {
      bounds <- get_param_bounds(self, optim_transform = FALSE)
      for (idx in idx_probit) {
        lb <- bounds$lower[as.character(idx)]
        ub <- bounds$upper[as.character(idx)]
        self$parameters_value[idx] <- .inv_probit_transform(self$parameters_value[idx], lb, ub)
      }
    }
  }

  if(.check_values){
    check_parameters_inbounds(self)
  }
  return(self)
}


#' @rdname set_param_bounds
#' @export
set_param_bounds.ModelObject <- function(self, pt, meta, dissemination, ...) {
  if (rlang::is_missing(pt) & rlang::is_missing(meta) & rlang::is_missing(dissemination)) {
    stop_api_missing_submodel_arg()
  }

  if (!rlang::is_missing(pt)) {
    pt <- as.list(pt)
    pt_args <- rlist::list.prepend(pt, self$pt_growth)
    self$pt_growth <- do.call(set_param_bounds, pt_args)
  }

  if (!rlang::is_missing(meta)) {
    meta <- as.list(meta)
    meta_args <- rlist::list.prepend(meta, self$meta_growth)
    self$meta_growth <- do.call(set_param_bounds, meta_args)
  }

  if (!rlang::is_missing(dissemination)) {
    dissemination <- as.list(dissemination)
    diss_args <- rlist::list.prepend(dissemination, self$dissemination)
    self$dissemination <- do.call(set_param_bounds, diss_args)
  }
  
  check_parameters_inbounds(self)
  
  return(self)
}


#' @rdname set_data
#' @export
set_data.ModelObject <- function(self, tumor, tte, ...) {

  if (all(rlang::is_missing(tumor), rlang::is_missing(tte))) {
    stop_data_missing_arg(c("tumor", "tte"))
  }

  if (!rlang::is_missing(tumor)) {
    self <- set_data_tumor(self, tumor)
  }

  if (!rlang::is_missing(tte)) {
    self <- set_data_tte(self, tte)
  }

  self
}


#' @export
set_data_tumor.ModelObject <- function(self, data, ...) {
  self$data <- set_data_tumor(self$data, data)

  self
}

#' @export
set_data_tte.ModelObject <- function(self, data, ...) {
  self$data <- set_data_tte(self$data, data)

  self
}