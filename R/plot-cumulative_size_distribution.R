#' @rdname plot_cumulative_size_distribution
#'
#' @details
#' For a [ModelObject], plots the number of metastases of size at least `x` against `x` (cells), as step curves for the model prediction ([meta_distrib()]) and for the metastases observed in the tumor data at `time`.
#'
#' @param time \[numeric\] Clinical time (days from diagnosis) at which to compare the distributions. It must be one of the observation times of the tumor data, otherwise the call errors (class `err_data_time_not_found`).
#' @param min_size \[numeric\] Smallest predicted metastasis size shown (cells), passed to [meta_distrib()]. Default 1.
#' @param panel_width \[numeric\] Width of Simpson integration panels (days). Default 80.
#'
#' @export
plot_cumulative_size_distribution.ModelObject <- function(self, time, min_size = 1, panel_width = 80, ...) {
  .check_arg(time, "numeric")

  data <- get_data_tumor(self) %>%
    dplyr::filter(.data[["value"]] >= 0) %>%
    dplyr::filter(.data[["time"]] == .env[["time"]])
  if (nrow(data) == 0) {
    stop_data_time_not_found(time, unique(get_data_tumor(self)$time))
  }

  predicted_distrib <- meta_distrib(self, time, min_size, panel_width)
  csd_predict <- table(sort(predicted_distrib))
  csd_predict_x <- c(0, as.numeric(names(csd_predict)))
  csd_predict_y <- rev(cumsum(rev(c(as.numeric(csd_predict), 0))))

  csd_data <- table(sort(data[["value"]]))
  csd_data_x <- c(0, as.numeric(names(csd_data)))
  csd_data_y <- rev(cumsum(rev(c(as.numeric(csd_data), 0))))

  ggplot(tibble::tibble(
    x = c(csd_predict_x, csd_data_x),
    y = c(csd_predict_y, csd_data_y),
    group = rep(c("model", "data"), times = c(length(csd_predict_x), length(csd_data_x)))
  )) +
    geom_step(aes(x = .data[["x"]], y = .data[["y"]], color = .data[["group"]], group = .data[["group"]], linetype = .data[["group"]])) +
    labs(
      title = glue::glue("Cumulative size distribution at time = {time}"),
      x = "Metastasis size",
      # plotmath rather than a Unicode greater-or-equal sign, which pdf() cannot encode in Latin-1.
      y = quote("Cumulative number of metastases (size" >= x * ")")
    )

}