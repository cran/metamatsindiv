#' @export
plot_meta_distrib.ModelObject <- function(self, time, breaks = c(0, 5, 10, 15, 20, 25, 30, 35, 40, 45), panel_width = 80, t_max = 40 * 365, ...) {

  .check_arg(breaks, "numeric")
  bins <- breaks[-1]

  .check_arg(panel_width, "numeric")
  .validate(panel_width, .validate_length)

  .check_arg(t_max, "numeric")
  .validate(t_max, .validate_length)

  if (!supports_direct_integration(self)) {
    unimplemented("ODE model")
  }

  # Ensure minimal data
  .minimal_tumor_data(self)
  t_diag <- get_t_diag(self)


  # data preparation
  data <- self %>%
    get_data_tumor() %>%
    dplyr::filter(.data[["tumor_id"]] != 0) %>%
    dplyr::mutate(
      time_computation = time,
      true_data = TRUE
    )

  if (!rlang::is_missing(time)) {
    .check_arg(time, "numeric")
    data <- dplyr::filter(data, .data[["time"]] == .env[["time"]])
  }


  data <- dplyr::mutate(data, size = cell2diam(.data[["value"]]))
  breaks_labels <- glue("{breaks[-length(breaks)]} - {breaks[-1]}")

  df_bins <- unique(data$time) %>%
    purrr::map_dfr(~ tibble::tibble(
      bins_borders = breaks,
      size = diam2cell(.data[["bins_borders"]]),
      time = .x
    )) %>%
    dplyr::mutate(
      size = dplyr::case_when(.data[["bins_borders"]] == 0 ~ 1, TRUE ~ .data[["size"]]),
      time_N = .data[["time"]] + t_diag - time_to_growth(self, .data[["size"]], birth_time = 0, t_diag = -1, type = "meta")
    ) %>%
    dplyr::arrange(.data[["time_N"]]) %>%
    dplyr::filter(.data[["time_N"]] > 0) %>%
    dplyr::mutate(
      N = floor(compute_metastasis_count(self, .data[["time_N"]] - t_diag, panel_width)),
      N = dplyr::case_when(time_N > .data[["time"]] + t_diag ~ 0, TRUE ~ .data[["N"]]),
      temp = .data[["time_N"]] > .data[["time"]] + t_diag
    ) %>%
    dplyr::arrange(.data[["time"]], dplyr::desc(.data[["bins_borders"]])) %>%
    dplyr::group_by(.data[["time"]]) %>%
    dplyr::reframe(
      x = .data[["bins_borders"]],
      y = diff(c(.data[["N"]], 0)),
      type = "Model"
    ) %>%
    dplyr::filter(.data[["x"]] != breaks[1]) %>%
    dplyr::mutate(
      x = purrr::map_dbl(.data[["x"]], ~ which(.x == breaks[-1]))
    )

  df_plot <- data %>%
    dplyr::group_by(.data[["time"]]) %>%
    dplyr::reframe(
      table = table(cut(.data[["size"]] %>% round(), breaks = breaks, right = FALSE, include.lowest = TRUE, label = FALSE)),
      y     = as.numeric(.data[["table"]]),
      x     = as.numeric(names(.data[["table"]])),
      type  = "Data"
    ) %>%
    dplyr::select(-all_of("table")) %>%
    dplyr::bind_rows(df_bins) %>%
    dplyr::filter(!is.na(.data[["y"]])) %>%
    tidyr::complete(.data[["x"]], .data[["type"]], fill = list(y = 0))

  ggplot(df_plot) +
    geom_col(
      aes(
        x = .data[["x"]],
        y = .data[["y"]],
        fill = .data[["type"]]
      ),
      width = 0.5,
      position = "dodge2"
    ) +
    scale_x_discrete(
      limits = as.character(seq_along(bins)),
      labels = breaks_labels,
      guide = guide_axis(angle = 45)
    ) +
    scale_y_continuous(
      name = "Number of metastases",
      expand = expansion(c(0, 0.05))
    ) +
    {
      if (length(unique(data$time)) > 1)
        facet_wrap(
          ~time,
          ncol = 2,
          scales = "free_x",
          labeller = as_labeller(function(.x) glue("Time = {round(as.numeric(.x)/30)} months post diag"))
        )
    } +
    ggtitle(self$name) +
    theme(
      axis.ticks.x = element_blank(),
      strip.background = element_blank(),
      strip.text.x = element_text()
    ) +
    scale_fill_grey(start = 0, end = .7, limits = c("Data", "Model")) +
    xlab("Size of metastases (mm)")
}


#' Plot Model Predictions and Data
#'
#' Visualizes tumor growth trajectories predicted by the model alongside
#' observed data points. Shows the primary tumor and all metastases over time.
#'
#' @param x \[ModelObject\] The model object to plot
#' @param panel_width_plot \[numeric\] Width of Simpson integration panels for plotting (days). Default 10.
#' @param panel_width_model \[numeric\] Width of Simpson integration panels for model simulation (days). Default 80.
#' @param t_max_plot \[numeric\] Maximum time to plot (days from diagnosis). If missing,
#'   automatically determined from data.
#' @param .point_size \[numeric\] Size of data points in the plot. Default 8.
#' @param ... Additional arguments (ignored)
#'
#' @return A ggplot2 object showing:
#'   - Lines for predicted tumor growth trajectories (PT in orange, metastases in blue)
#'   - Points for observed tumor sizes from the attached data
#'   - Y-axis in tumor diameter (mm) with log scale
#'   - X-axis in years from diagnosis
#'
#' @details
#' The plot displays the model's prediction of how tumors grow over time:
#' - The primary tumor trajectory starts from the inferred birth time
#' - Each metastasis trajectory starts from its computed birth time
#' - Observed data points are overlaid to show model fit quality
#'
#' The model must have data attached (at minimum, PT size at diagnosis).
#'
#' @seealso [plot_meta_distrib()] for size distribution plots,
#'   [plot_meta_number()] for metastasis count over time,
#'   [ModelObject] for the model class
#'
#' @examples
#' # Create and plot a model
#' model <- Model_Gompertz(
#'   alpha = 0.003, mu = 5e-11, K = 1e12,
#'   data = DataIndiv(tumor_data = tibble::tibble(
#'     tumor_id = c(0, 1, 2),
#'     time = c(0, 365, 365),
#'     value = c(diam2cell(15), diam2cell(5), diam2cell(8))
#'   ))
#' )
#' plot(model)
#'
#' # Customize the plot
#' plot(model, t_max_plot = 2 * 365, panel_width_plot = 5)
#'
#' @export
plot.ModelObject <- function(x, panel_width_plot = 10, panel_width_model = 80, t_max_plot, .point_size = 8, ...) {
  self <- x  # Alias for consistency with internal code

  .check_arg(panel_width_plot, "numeric")
  .validate(panel_width_plot, .validate_length)
  .check_arg(panel_width_model, "numeric")
  .validate(panel_width_model, .validate_length)

  if (!rlang::is_missing(t_max_plot)) {
    .check_arg(t_max_plot, "numeric")
    .validate(t_max_plot, .validate_length)
    t_max_plot = t_max_plot + get_t_diag(self)
  } else {
    .minimal_pt_data(self)
    data = get_data_tumor(self)
    t_max_plot = (max(data$time) + get_t_diag(self)) *  1.05
  }


  df_data <- get_data_tumor(self) %>%
    transmute(
      .data[["tumor_id"]],
      tumor_type = factor(
        .data[["tumor_id"]] > 0,
        levels = c(FALSE, TRUE),
        labels = c("PT", "meta")
      ),
      x = .data[["time"]],
      y = .data[["value"]]
    )

  plot_grid <- seq(0, t_max_plot, panel_width_plot)
  b_times <- meta_birth_times(self, panel_width = panel_width_model, t_max = t_max_plot)
  tumor_ids <- seq_along(b_times)

  df_plot <- purrr::map2_dfr(
    c(0, b_times),
    c(0, tumor_ids),
    function(birth_time, id) {
      grid <- c(birth_time, plot_grid[plot_grid > birth_time])
      type = if (id == 0) "PT" else "meta"

      tibble::tibble(
        x = grid - get_t_diag(self),
        y = growth(self, grid - birth_time, birth_time = birth_time, t_diag = get_t_diag(self), type = type),
        tumor_id = id,
        tumor_type = factor(
          .data[["tumor_id"]] > 0,
          levels = c(FALSE, TRUE),
          labels = c("PT", "meta")
        )
      )
    }
  )
  ggplot(df_plot, aes(x = .data[["x"]], y = .data[["y"]], group = .data[["tumor_id"]])) +
    geom_line(aes(color = .data[["tumor_type"]], linewidth = .data[["tumor_type"]])) +
    geom_point(
      aes(shape = .data[["tumor_type"]], fill = .data[["tumor_type"]], color = .data[["tumor_type"]]),
      size = .point_size / .pt,
      data = df_data
    ) +
    scale_linewidth_manual(
      "Tumor type",
      limits = c("PT", "meta"),
      labels = c("Primary tumor", "Metastasis"),
      values = c(1, .5)
    ) +
    scale_color_manual(
      "Tumor type",
      limits = c("PT", "meta"),
      labels = c("Primary tumor", "Metastasis"),
      values = c("#D55E00", "#0072B2")
    ) +
    scale_fill_manual(
      "Tumor type",
      limits = c("PT", "meta"),
      labels = c("Primary tumor", "Metastasis"),
      values = c("#D55E00", "#0072B2")
    ) +
    scale_shape_manual(
      "Tumor type",
      limits = c("PT", "meta"),
      labels = c("Primary tumor", "Metastasis"),
      values = c(16, 24)
    ) +
    scale_y_continuous(
      expand = expansion(c(0, 0.05)),
      transform = trans_tumor
    ) +
    scale_x_continuous(transform = trans_year, expand = expansion(c(0.05, 0))) +
    ylab("Tumor size (mm)") +
    xlab("Time (years)") +
    ggtitle("Model prediction and data")
}

#' @export
plot_meta_number.ModelObject <- function(self, v_vis = 5, panel_width = 80, t_min = NULL, t_max = NULL, ...) {

  data <- get_data_tumor(self)

  if (is.null(t_max)) {
    t_max = max(data$time)
  }
  t_max_rel = t_max
  t_max = t_max + get_t_diag(self)

  if (is.null(t_min)) {
    t_min = -get_t_diag(self)
  }


  # time_grid is in simulation time, but compute_metastasis_count expects clinical time
  sim_time_grid <- pmax(0, seq(t_min, t_max, 1) + get_t_diag(self) - time_to_growth(self, diam2cell(v_vis), birth_time = 0, t_diag = -1, type = "meta"))
  clinical_time_grid <- sim_time_grid - get_t_diag(self)
  model_number <- tibble::tibble(
    time = seq(t_min, t_max, 1),
    n_meta = as.integer(compute_metastasis_count(self, clinical_time_grid, panel_width))
  ) %>%
    filter(.data[["time"]] <= t_max_rel)


  data_points <- data %>%
    filter(.data[["tumor_id"]] > 0) %>%
    group_by(.data[["time"]]) %>%
    summarise(n_meta = n())


  .breaks <- function(.x) {
    seq(0, ceiling(.x[2] / 365), length.out = 5) * 365
  }

  ggplot() +
    geom_step(
      aes(x = .data[["time"]], y = .data[["n_meta"]]),
      data = model_number,
      inherit.aes = FALSE
    ) +
    geom_point(
      aes(x = .data[["time"]], y = .data[["n_meta"]]),
      data = data_points,
      inherit.aes = FALSE
    ) +
    {
      if (nrow(data_points) > 0)
        geom_vline(
          xintercept = min(pull(data_points, .data[["time"]])),
          linetype = 2
        )
    } +
    scale_x_continuous(
      breaks = .breaks,
      labels = ~ .x / 365
    ) +
    xlab("Time (years)") +
    ylab("Number of metastases") +
    ggtitle("Number of visible metastases")

}

#' @export
plot_meta_distrib_circle.ModelObject <- function(self, time, t_max = 0, panel_width = 80, v_vis = 3, .nudge = 10, limits = ggplot2::waiver(), breaks = ggplot2::waiver(), max_size_on_screen = 10, ...) {

  data <- get_data_tumor(self)
  if (!time %in% data$time) stop_data_time_not_found(time, unique(data$time))

  b_times <- meta_birth_times(self, panel_width = panel_width, t_max = get_t_diag(self) + t_max)

  df_model <- tibble::tibble(b_times = b_times) %>%
    filter(b_times <= time + get_t_diag(self) - time_to_growth(self, diam2cell(v_vis), birth_time = 0, t_diag = -1, type = "meta")) %>%
    mutate(
      value = growth(self, time + get_t_diag(self) - b_times, birth_time = b_times, t_diag = get_t_diag(self), type = "meta"),
      size = cell2diam(.data[["value"]]),
      x_translate = c(0, cumsum(0.75 * c(.data[["size"]][1] / 2, .data[["size"]][-c(1, length(.data[["size"]]))]) + .nudge))[seq_along(.data[["value"]])],
      type = "Model",
      b_times = NULL,
      order = dplyr::row_number()
    )

  df_data <- data %>%
    filter(.data[["time"]] == .env[["time"]]) %>%
    arrange(desc(.data[["value"]])) %>%
    mutate(
      size = cell2diam(.data[["value"]]),
      type = "Data",
      order = dplyr::row_number()
    )

  if (inherits(limits, "waiver")) {
    suppressWarnings({
      max_data <- max(df_data$size, na.rm = TRUE)
      max_model <- max(df_model$size, na.rm = TRUE)
      limits <- c(0, max(max_data, max_model))
    })
  }
  if (inherits(breaks, "waiver")) {
    breaks <- sort(unique(df_data$size))
  }
  scale_factor <- max_size_on_screen / limits[2]

  .radius <- function(x) {
    scale_factor * 0.75 * x / 2
  }
  .nudge <- scale_factor * .nudge
  df_plot <- df_data  %>%
    bind_rows(df_model) %>%
    mutate(translate_size = suppressWarnings(max(.data[["size"]])), .by = "order") %>%
    mutate(x_translate = cumsum(c(
      .radius(.data[["translate_size"]][1]),
      .radius(.data[["translate_size"]][seq(1, n() - 1)]) + .nudge + .radius(.data[["translate_size"]][seq(2, n())])
    ))[1:n()],
    .by = "type")

  ggplot(df_plot) +
    geom_point_baseline(
      aes(size = .data[["size"]], x_translate = .data[["x_translate"]], color = .data[["type"]]),
      x = 0,
      y = 0
    ) +
    facet_grid(rows = vars(.data[["type"]])) +
    scale_x_continuous(limits = c(0, NA), oob = function(x, ...) x, expand = expansion()) +
    scale_radius(name = "Diameter", limits = limits, range = c(0, max_size_on_screen), breaks = breaks) +
    scale_color_grey(start = 0, end = .7, limits = c("Data", "Model")) +
    theme_void() +
    theme(strip.text = element_blank())
}
