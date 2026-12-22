## Conversion methods ----

#' Convert to GrowthMeta object
#'
#' Converts a GrowthSubModel to a GrowthMeta object for metastasis modeling.
#'
#' @param self \[GrowthSubModel\] The growth submodel to convert
#' @param ... Additional arguments passed to methods (e.g., `indep_growth`)
#'
#' @return \[GrowthMeta\] A GrowthMeta object
#'
#' @seealso [GrowthMeta], [as.GrowthPT()]
#'
#' @examples
#' growth_model <- Growth_Gompertz_alpha_K(idx = c(1, 2))
#' as.GrowthMeta(growth_model, indep_growth = TRUE)
#'
#' @export
as.GrowthMeta <- function(self, ...) {
  UseMethod("as.GrowthMeta", self)
}


#' Convert to GrowthPT object
#'
#' Converts a GrowthSubModel to a GrowthPT object for primary tumor modeling.
#'
#' @param self \[GrowthSubModel\] The growth submodel to convert
#' @param ... Additional arguments passed to methods (e.g., `pt_dim`, `pt_dimnames`)
#'
#' @return \[GrowthPT\] A GrowthPT object
#'
#' @seealso [GrowthPT], [as.GrowthMeta()]
#'
#' @examples
#' growth_model <- Growth_Gompertz_alpha_K(idx = c(1, 2))
#' as.GrowthPT(growth_model)
#'
#' @export
as.GrowthPT <- function(self, ...) {
  UseMethod("as.GrowthPT", self)
}