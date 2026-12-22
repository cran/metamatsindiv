#' ggplot scale transform for time in days to year
#'
#' A [scales::trans_new()] transformation that shows a time axis in days with breaks and labels in years.
#'
#' @examples
#' trans_year$transform(c(365.25, 730.5))
#'
#' # Time in days on the x axis, labelled in years
#' df <- data.frame(t = c(0, 3650), V = diam2cell(c(1, 30)))
#' ggplot2::ggplot(df, ggplot2::aes(t, V)) +
#'   ggplot2::geom_line() +
#'   ggplot2::scale_x_continuous(transform = trans_year)
#'
#' @export
trans_year <- scales::trans_new(name = "trans_year",
                                transform = function(x) x / 365.25,
                                inverse = function(x) x * 365.25,
                                breaks = function(x, n = 5){
                                   x <- x / 365.25
                                   rng <- range(x)
                                   labeling::extended(rng[1], rng[2], n) * 365.25
                                }, 
                                format = scales::label_number(scale = 1 / 365.25))



# Tricks to ensure that local functions are declared before the trans_tumor object is created

.cell2diam <- function(...) cell2diam(...)
.diam2cell <- function(...) diam2cell(...)

#' ggplot scale transform for plot expressed in number of cells
#'
#' A [scales::trans_new()] transformation that shows sizes in cells on a diameter scale, with breaks and labels in mm (see [cell2diam()]).
#'
#' @examples
#' trans_tumor$transform(diam2cell(c(5, 10)))
#'
#' # Sizes in cells on the y axis, labelled in mm
#' df <- data.frame(t = c(0, 3650), V = diam2cell(c(1, 30)))
#' ggplot2::ggplot(df, ggplot2::aes(t, V)) +
#'   ggplot2::geom_line() +
#'   ggplot2::scale_y_continuous(transform = trans_tumor)
#'
#' @export
trans_tumor <- scales::trans_new(
    "tumor-cell-to-diam",
    .cell2diam,
    .diam2cell,
    breaks = function(x, n = 5) {
        x <- x[is.finite(x)]
        x <- .cell2diam(x)
        if (length(x) == 0) {
            return(numeric())
        }
        rng <- range(x)
        .diam2cell(labeling::extended(rng[1], rng[2], n))
    },
    format = function(x) scales::label_number()(.cell2diam(x)),
    domain = c(-Inf, Inf)
)