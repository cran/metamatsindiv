#' Report unimplemented functionality
#'
#' Raises an error for functionality that is not yet implemented.
#'
#' @param msg [character] Message describing the unimplemented feature
#'
#' @return Never returns, always raises an error
#'
#' @keywords internal
unimplemented <- function(msg){
  stop_unimplemented(msg)
}


#' Convert tumor diameter to cell count
#'
#' Converts tumor diameter (in mm) to number of cells, assuming spherical
#' tumors with a cell density of 10^6 cells per cubic mm.
#'
#' @param x [numeric] Tumor diameter in millimeters
#'
#' @return [numeric] Number of cells
#'
#' @details Uses the formula for spherical volume:
#' \deqn{N = \frac{\pi d^3}{6} \times 10^6}
#' where d is the diameter in mm and N is the cell count.
#'
#' @seealso [cell2diam()] for the inverse conversion
#'
#' @examples
#' # Convert a 15mm tumor diameter to cell count
#' diam2cell(15)
#'
#' # Convert multiple diameters
#' diam2cell(c(5, 10, 15, 20))
#'
#' @export
diam2cell <- function(x){
    cpp_diam2cell(x)
}

#' Convert cell count to tumor diameter
#'
#' Converts number of cells to tumor diameter (in mm), assuming spherical
#' tumors with a cell density of 10^6 cells per cubic mm.
#'
#' @param x [numeric] Number of cells
#'
#' @return [numeric] Tumor diameter in millimeters
#'
#' @details Uses the inverse formula:
#' \deqn{d = \left(\frac{6N}{\pi} \times 10^{-6}\right)^{1/3}}
#' where N is the cell count and d is the diameter in mm.
#'
#' @seealso [diam2cell()] for the inverse conversion
#'
#' @examples
#' # Convert cell count back to diameter
#' cells <- diam2cell(15)  # ~1.77e9 cells
#' cell2diam(cells)  # Returns 15
#'
#' # Verify round-trip conversion
#' original <- c(5, 10, 15, 20)
#' cell2diam(diam2cell(original))  # Returns original values
#'
#' @export
cell2diam <- function(x){
    cpp_cell2diam(x)
}

#' Compute dissemination rate
#'
#' Computes the effective dissemination rate from mu and gamma parameters,
#' using a reference tumor size of 10mm diameter.
#'
#' @param mu [numeric] Base dissemination rate parameter
#' @param gamma [numeric] Fractal dimension (power law exponent)
#'
#' @return [numeric] Effective dissemination rate
#'
#' @details The dissemination rate is computed as:
#' \deqn{d = \mu \times N_{10}^{\gamma}}
#' where \eqn{N_{10}} is the number of cells in a 10mm diameter tumor.
#'
#' @examples
#' # Metastases seeded per day by a 10 mm primary tumor
#' dissrate(mu = 1e-12, gamma = 1)
#'
#' @export
dissrate <- function(mu, gamma) {
  mu * diam2cell(10) ** gamma
}