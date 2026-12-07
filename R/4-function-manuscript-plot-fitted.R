function_manuscript_fitted_figures <- function(results, plot_key, i, model_prefix, base_size, out_dir, reliability) {
  plot_order <- plot_key$data[[i]]$index
  model_type <- plot_key$model[[i]]
  assay <- plot_key$assay_group[[i]]
  text <- plot_key$text[[i]]
  
  sub <- results |>
    dplyr::filter(index %in% plot_order) |>
    dplyr::mutate(index = factor(index, levels = plot_order)) |>
    dplyr::arrange(index) |>
    dplyr::mutate(
      mark = dplyr::case_when(
        dplyr::row_number() == dplyr::n() - 1 ~ 2L,
        # second-to-last row
        (dplyr::row_number() - 1) %% 3 == 0 ~ 1L,
        # every 3rd row starting at 1
        TRUE ~ 0L
      ),
      row_num = dplyr::row_number(),
      tag_label = LETTERS[row_num]
    ) 
  
  # select the correct fitted plot column for this model_type
  if (model_type == "sigmoid") {
    fitted1 <- sub |> dplyr::mutate(selected_plot = fitted2_lm_sigmoid_plot)
  } else {
    fitted1 <- sub |> dplyr::mutate(selected_plot = fitted2_lm_spline_plot)
  }
  
  axis_limits <- fitted1$data |>
    purrr::list_rbind() |>
    dplyr::summarise(
      xmin = min(pretiter_log2, na.rm = TRUE),
      xmax = max(pretiter_log2, na.rm = TRUE),
      ymin = min(titer_increase_log2, na.rm = TRUE),
      ymax = max(titer_increase_log2, na.rm = TRUE)
    )
  
  fitted2 <- fitted1 |>
    dplyr::mutate(
      selected_plot =
        purrr::pmap(
          list(selected_plot, mark, tag_label),
          function(plot, m, tag) {
            
            base_theme <- switch(
              as.character(m),
              "1" = ggplot2::theme(
                axis.title.x = ggplot2::element_blank()
              ),
              "0" = ggplot2::theme(
                axis.title.x = ggplot2::element_blank(),
                axis.title.y = ggplot2::element_blank(),
                axis.text.y  = ggplot2::element_blank()
              ),
              "2" = ggplot2::theme(
                axis.title.y = ggplot2::element_blank(),
                axis.text.y  = ggplot2::element_blank()
              )
            )
            
            add_tag(
              plot +
                ggplot2::coord_cartesian(
                  ylim = c(axis_limits$ymin, axis_limits$ymax) # only enforce common y axis
                ) +
                base_theme, tag)
          }
        ),
      selected_plot = dplyr::if_else(assay == "ELISA",
        purrr::pmap(
          list(selected_plot, mark, tag_label),
          function(plot, m, tag) {

            base_theme <- switch(
              as.character(m),
              "1" = ggplot2::theme(
                axis.title.x = ggplot2::element_blank()
              ),
              "0" = ggplot2::theme(
                axis.title.x = ggplot2::element_blank(),
                axis.title.y = ggplot2::element_blank(),
                axis.text.y  = ggplot2::element_blank()
              ),
              "2" = ggplot2::theme(
                axis.title.y = ggplot2::element_blank(),
                axis.text.y  = ggplot2::element_blank()
              )
            )

            add_tag(
              plot +
                ggplot2::coord_cartesian(
                  ylim = c(axis_limits$ymin, axis_limits$ymax), # only enforce common y axis
                  xlim = c(NA, 10)
                ) +
                base_theme, tag)
          }
        ),
        selected_plot
      )
    )
  
  fitted_main <- patchwork::wrap_plots(
    fitted2 |> dplyr::pull(selected_plot),
    ncol = 3,
    byrow = TRUE
  ) +
    patchwork::plot_layout(
      guides = "collect",
      axis_titles = "collect_y",
      axes = "collect_y"
    ) &
    # ggplot2::theme(plot.tag.position = c(0.15, 0.8)) &
    ggplot2::theme(
      plot.tag.position = c(0.05, 0.8),
      legend.position = "bottom",
      legend.key.width = ggplot2::unit(15, "mm"),
      legend.key.height = ggplot2::unit(5, "mm"),
      plot.title = ggplot2::element_text(size = base_size * 1.5), 
      strip.text = ggplot2::element_text(size = base_size * 1.5),
      # strip.text = ggplot2::element_blank(),
      axis.title = ggplot2::element_text(size = base_size * 1.6),
      axis.text = ggplot2::element_text(size = base_size * 1.4),
      legend.title = ggplot2::element_text(size = base_size * 1.5),
      legend.text = ggplot2::element_text(size = base_size * 1.4)
    )
  
  # allow non-hai to varying x axes
  if (assay == "hai") {
    fitted_main <- fitted_main &
      ggplot2::coord_cartesian(
        xlim = c(axis_limits$xmin, axis_limits$xmax),
        ylim = c(axis_limits$ymin, axis_limits$ymax)
      )
  }
  
  text_tag <- dplyr::if_else(text == "main", "manuscript", "supplement")
  
  ggplot2::ggsave(
    filename = here::here(out_dir, glue::glue(
      "fig-{model_prefix}-fitted-lm-{model_type}-{assay}-{text_tag}-{reliability}.png"
    )
    ),
    plot = fitted_main,
    units = "mm",
    width = 180,
    height = 180 * (10/19),
    # width = 19,
    # height = 10,
    dpi = 600
  )
  
}

