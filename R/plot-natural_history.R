#' @rdname natural_history
#'
#' @param t_max \[numeric\] End of the time window, in simulation time (days from the birth of the primary tumor)
#' @param scenarios \[list\] Named list of treatment scenarios. Each element is a function that takes the [ModelObject] and returns the treated [ModelObject], e.g. `function(m) with_resection(m)`. Default: a single scenario `untreated` that leaves the model unchanged.
#' @param t_diag \[numeric\] Time of diagnosis in simulation time. If `NULL` (default), it is computed from the size of the primary tumor at diagnosis in the tumor data ([get_t_diag()]). If given, the model is anchored to it and does not need any data.
#' @param time_step \[numeric\] Step of the time grid on which the sizes are computed (days). Default `t_max / 1000`.
#' @param panel_width \[numeric\] Width of Simpson integration panels (days), passed to [meta_birth_times()]. Default 80.
#' @param max_births \[numeric\] Largest number of metastases a scenario may predict, passed to [meta_birth_times()]. Default 1e6.
#'
#' @export
natural_history.ModelObject <- function(self, t_max, scenarios = list(untreated = identity), t_diag = NULL, time_step = t_max / 1000, panel_width = 80, max_births = 1e6, ...) {
  .check_arg(t_max, "numeric")
  .validate(t_max, .validate_length)
  .check_arg(scenarios, "list")
  .validate(scenarios, .validate_scenarios)
  .check_arg(t_diag, "numeric", null = TRUE)
  .validate(t_diag, .validate_length)
  .check_arg(time_step, "numeric")
  .validate(time_step, .validate_length)

  if (!is.null(t_diag)) {
    # The diagnosis is only defined by the size of the PT at diagnosis: give the model the size its own PT has at t_diag.
    self <- set_data_tumor(self, tibble::tibble(
      tumor_id = 0,
      time = 0,
      value = growth(self, t_diag, birth_time = 0, t_diag = t_diag, type = "PT")
    ))
  }

  purrr::imap_dfr(scenarios, function(treatment, scenario) {
    model <- treatment(self)
    if (!inherits(model, "ModelObject")) {
      stop_validation(scenarios, "scenarios", c(x = glue("Scenario `{scenario}` does not return a ModelObject")), sys.call(-1))
    }
    t_diag <- get_t_diag(model)
    births <- meta_birth_times(model, t_max = t_max, panel_width = panel_width, max_births = max_births)
    grid <- seq(0, t_max, by = time_step)

    # The diagnosis time belongs to both phases of the PT so that the two parts of the curve connect.
    pt_grid <- sort(unique(c(grid, t_diag)))
    pt_time <- c(pt_grid[pt_grid <= t_diag], pt_grid[pt_grid >= t_diag])
    pt <- tibble::tibble(
      tumor_id = 0L,
      tumor_type = "PT",
      birth_time = 0,
      phase = rep(c("pre", "post"), c(sum(pt_grid <= t_diag), sum(pt_grid >= t_diag))),
      time = pt_time,
      size = growth(model, pt_time, birth_time = 0, t_diag = t_diag, type = "PT"),
      parent_size = NA_real_
    )

    metas <- purrr::imap_dfr(births, function(birth, id) {
      # Same split at diagnosis as the PT for a metastasis born before it
      time <- c(birth, grid[grid > birth])
      n_pre <- 0
      if (birth <= t_diag) {
        time <- sort(unique(c(time, t_diag)))
        n_pre <- sum(time <= t_diag)
        time <- c(time[time <= t_diag], time[time >= t_diag])
      }
      tibble::tibble(
        tumor_id = id,
        tumor_type = "meta",
        birth_time = birth,
        phase = rep(c("pre", "post"), c(n_pre, length(time) - n_pre)),
        time = time,
        size = growth(model, time - birth, birth_time = birth, t_diag = t_diag, type = "meta"),
        parent_size = growth(model, birth, birth_time = 0, t_diag = t_diag, type = "PT")
      )
    })

    dplyr::bind_rows(pt, metas) %>%
      dplyr::mutate(scenario = scenario, t_diag = t_diag, .before = 1)
  }) %>%
    dplyr::mutate(
      scenario = factor(.data[["scenario"]], levels = names(scenarios)),
      tumor_type = factor(.data[["tumor_type"]], levels = c("PT", "meta")),
      phase = factor(.data[["phase"]], levels = c("pre", "post"))
    )
}


#' @rdname plot_natural_history
#'
#' @inheritParams natural_history.ModelObject
#' @param seeding \[character\] Name(s) of the scenario(s) whose metastases are drawn. With one name (default: the first scenario), a single panel shows the primary tumor of every scenario and the metastases of that scenario. With several names, one panel per scenario shows its primary tumor and its metastases.
#' @param size_limits \[numeric\] Limits of the size axis (cells). Sizes below the lower limit (e.g. a resected tumor of size 0) are drawn at the lower limit. `NA` for the largest size. Default `c(0.5, NA)`.
#' @param linewidth \[numeric\] Width of the growth curves (mm); the seeding arrows are 0.6 times as wide. Default 0.5.
#' @param show_seeding \[logical\] Draw an arrow from the primary tumor at the birth of each metastasis. Default `TRUE`.
#'
#' @export
plot_natural_history.ModelObject <- function(self, t_max, scenarios = list(untreated = identity), seeding = names(scenarios)[1], t_diag = NULL, time_step = t_max / 1000, size_limits = c(0.5, NA), linewidth = 0.5, show_seeding = TRUE, panel_width = 80, max_births = 1e6, ...) {
  .check_arg(seeding, "character")
  .validate(seeding, .validate_values, values = names(scenarios))
  .check_arg(size_limits, "numeric")
  .validate(size_limits, .validate_length, length = 2)
  .check_arg(linewidth, "numeric")
  .validate(linewidth, .validate_length)
  .check_arg(show_seeding, "logical")
  .validate(show_seeding, .validate_length)

  history <- natural_history(
    self, t_max = t_max, scenarios = scenarios, t_diag = t_diag,
    time_step = time_step, panel_width = panel_width, max_births = max_births
  )

  facet <- length(seeding) > 1
  history <- history %>%
    dplyr::filter(
      .data[["scenario"]] %in% seeding |
        (!facet & .data[["tumor_type"]] == "PT")
    ) %>%
    # Scenarios usually share the history before diagnosis: draw it once per panel
    dplyr::filter(facet | !(duplicated(dplyr::pick("tumor_id", "phase", "time", "size")) & .data[["phase"]] == "pre")) %>%
    .clip_below(size_limits[1])
  if (is.na(size_limits[2])) {
    size_limits[2] <- max(history[["size"]])
  }

  seedings <- history %>%
    dplyr::filter(.data[["tumor_type"]] == "meta") %>%
    dplyr::distinct(.data[["scenario"]], .data[["tumor_id"]], .data[["birth_time"]], .data[["t_diag"]], .data[["parent_size"]]) %>%
    dplyr::mutate(
      parent_size = pmin(.data[["parent_size"]], size_limits[2]),
      phase = factor(ifelse(.data[["birth_time"]] <= .data[["t_diag"]], "pre", "post"), levels = c("pre", "post"))
    )

  diagnosis <- history %>%
    dplyr::distinct(.data[["scenario"]], .data[["t_diag"]])

  colors <- c(PT = "#D55E00", meta = "#0072B2")
  seeding_arrows <- if (show_seeding) {
    geom_segment(
      aes(
        x = .data[["birth_time"]], xend = .data[["birth_time"]],
        y = .data[["parent_size"]], yend = size_limits[1],
        linetype = .data[["phase"]]
      ),
      data = seedings, inherit.aes = FALSE, color = colors[["meta"]], linewidth = 0.6 * linewidth, show.legend = FALSE,
      arrow = grid::arrow(type = "open", length = unit(0.05, "npc"))
    )
  }

  p <- ggplot(history, aes(x = .data[["time"]], y = .data[["size"]])) +
    geom_rect(
      aes(xmin = -Inf, xmax = .data[["t_diag"]], ymin = size_limits[1], ymax = size_limits[2]),
      data = diagnosis, inherit.aes = FALSE, fill = "gray70", alpha = 0.4
    ) +
    seeding_arrows +
    geom_line(aes(
      color = .data[["tumor_type"]],
      linetype = .data[["phase"]],
      group = interaction(.data[["scenario"]], .data[["tumor_id"]], .data[["phase"]])
    ), linewidth = linewidth) +
    scale_color_manual(
      "Tumor type",
      values = colors,
      labels = c(PT = "Primary tumor", meta = "Metastasis")
    ) +
    scale_linetype_manual(
      NULL,
      values = c(pre = "solid", post = "dashed"),
      labels = c(pre = "Before diagnosis", post = "After diagnosis")
    ) +
    scale_x_continuous(
      "Time since tumor initiation (years)",
      transform = trans_year,
      limits = c(0, t_max),
      expand = expansion(c(0.02, 0))
    ) +
    scale_y_log10(
      "Tumor size (mm)",
      limits = size_limits,
      breaks = diam2cell(10^(-2:3)),
      labels = function(x) signif(cell2diam(x), 2),
      expand = expansion()
    )

  if (facet) {
    p <- p + facet_wrap(vars(.data[["scenario"]]))
  }
  p
}


#' Validate treatment scenarios
#'
#' Ensure that the scenarios are a named list of functions with unique names.
#'
#' @param x \[list\] Scenarios
#'
#' @return Invisibly TRUE if argument is valid, an error message otherwise
#' @keywords internal
.validate_scenarios <- function(x) {
  if (length(x) == 0 || is.null(names(x)) || any(names(x) == "") || anyDuplicated(names(x))) {
    return(c(x = "Scenarios must be a non-empty list with unique names"))
  }
  if (!all(purrr::map_lgl(x, is.function))) {
    return(c(x = "Each scenario must be a function that takes a ModelObject and returns a ModelObject"))
  }
  invisible(TRUE)
}


#' Draw sizes below a floor at the floor
#'
#' Sizes below `floor` are set to `floor`, and only the first point of each run below it is kept, so a resected tumor drops to the floor and its curve stops there.
#'
#' @param history \[tibble\] Output of [natural_history()]
#' @param floor \[numeric\] Smallest size drawn (cells)
#'
#' @return The filtered tibble
#' @keywords internal
.clip_below <- function(history, floor) {
  history %>%
    dplyr::group_by(.data[["scenario"]], .data[["tumor_id"]], .data[["phase"]]) %>%
    dplyr::arrange(.data[["time"]], .by_group = TRUE) %>%
    dplyr::filter(.data[["size"]] >= floor | dplyr::lag(.data[["size"]] >= floor, default = FALSE)) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(size = pmax(.data[["size"]], floor))
}
