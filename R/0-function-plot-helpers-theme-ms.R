theme_ms <- function(
    base_size = 12,
    # text_size_strip = 16,
    # text_size_axis_text = 12,
    # text_size_axis_title = 18,
    # text_size_title = 20,
    # text_size_subtitle = 16,
    # text_size_legend = 16,
    # text_size_legend_title = 18,
    # text_size_caption = 14,
    font_family = "",
    legend_box = "vertical",
    legend_position = "bottom",
    panel_spacing_lines = 2,
    margin_t = 6,
    margin_r = 6,
    margin_b = 6,
    margin_l = 6,
    ...
) {
  
  # Use theme_minimal() as a default
  ret <- ggplot2::theme_minimal(
    base_family = font_family,
    base_size = base_size,
    ...
  )
  
  # Everything that follows here is an update to a specific theme aspect. You
  # can customize any element listed in the documentation of `ggplot2::theme()`
  
  # WHITE background to prevent the annoying darkmode thingy
  ret$plot.background <- ggplot2::element_rect(
    fill = "white", color = "white"
  )
  
  ret$axis.text <- ggplot2::element_text(
    size = ggplot2::rel(1.5),
    color = "black"
  )
  
  ret$axis.title <- ggplot2::element_text(
    size = ggplot2::rel(1.7),
    color = "black"
  )
  
  ret$strip.text <- ggplot2::element_text(
    size = ggplot2::rel(1.6),
    color = "black",
    hjust = 0.5, 
    margin = ggplot2::margin(b = 2, t = 2)
  )
  
  ret$plot.subtitle <- ggplot2::element_text(
    size = ggplot2::rel(1.8),
    hjust = 0,
    margin = ggplot2::margin(b = 2)
  )
  
  ret$plot.title <- ggplot2::element_text(
    size = ggplot2::rel(2),
    hjust = 0,
    margin = ggplot2::margin(b = 2, l = 2)
  )
  
  ret$plot.caption <- ggplot2::element_text(
    size = ggplot2::rel(1.5)
  )
  
  ret$panel.spacing <- ggplot2::unit(panel_spacing_lines, "lines")
  
  ret$legend.text <- ggplot2::element_text(
    size = ggplot2::rel(1.5),
    color = "black"
  )
  
  ret$legend.title = ggplot2::element_text(
    size = ggplot2::rel(1.7),
    hjust = 0.5,
    color = "black"
  )
  
  ret$legend.box <- legend_box
  
  ret$legend.position <- legend_position
  
  ret$legend.justification <- "center"
  
  ret$plot.margin <- ggplot2::margin(
    t = margin_t,
    r = margin_r,
    b = margin_b,
    l = margin_l
  )
  
  return(ret)
}
