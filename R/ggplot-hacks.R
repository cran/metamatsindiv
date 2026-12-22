#' @import ggplot2
geom_point_baseline <- function(mapping = NULL, data = NULL,
                       stat = "identity", position = "identity",
                       ...,
                       na.rm = FALSE,
                       show.legend = NA,
                       inherit.aes = TRUE) {
  layer(
    data = data,
    mapping = mapping,
    stat = stat,
    geom = GeomPointBaseline,
    position = position,
    show.legend = show.legend,
    inherit.aes = inherit.aes,
    params = rlang::list2(
      na.rm = na.rm,
      ...
    )
  )
}

GeomPointBaseline <- ggproto("GeomPointBaseline", Geom,
  required_aes = c("x", "y"),
  non_missing_aes = c("size", "shape", "colour"),
  default_aes = aes(
    shape = 16, colour = "black", size = 1.5, fill = NA,
    alpha = NA, stroke = 0, x_translate = 0
  ),

  draw_panel = function(self, data, panel_params, coord, na.rm = FALSE) {
    if (is.character(data$shape)) {
      data$shape <- translate_shape_string(data$shape)
    }

    coords <- coord$transform(data, panel_params)

    stroke_size <- coords$stroke
    stroke_size[is.na(stroke_size)] <- 0

    size <- coords$size * .pt + stroke_size * .stroke / 2
    radius <- 0.75 * size / 2

    x_translate <- coords$x_translate * .pt
    x_translate[x_translate < 0] <- x_translate[x_translate < 0] - radius[x_translate < 0]
    x_translate[x_translate > 0] <- x_translate[x_translate > 0] + radius[x_translate > 0]

    ggname("geom_point",
      grid::pointsGrob(
        grid::unit(coords$x, "npc") + unit(x_translate, "pt"),
        grid::unit(coords$y, "npc") + unit(radius, "pt"),
        pch = coords$shape,
        gp = grid::gpar(
          col = scales::alpha(coords$colour, coords$alpha),
          fill = scales::alpha(coords$fill, coords$alpha),
          # Stroke is added around the outside of the point
          fontsize = size,
          lwd = coords$stroke * .stroke / 2
        )
      )
    )
  },

  draw_key = draw_key_point
)

# Copy of the unexported ggplot2:::ggname(): names a grob with a unique name built from prefix
ggname <- function(prefix, grob) {
  grob$name <- grid::grobName(grob, prefix)
  grob
}
