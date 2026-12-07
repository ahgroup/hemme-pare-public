function_manuscript_posterior_delta_figures <- function(results, plot_key, i, model_prefix, base_size, out_dir, reliability) {
  plot_order <- plot_key$data[[i]]$name
  model_type <- plot_key$model[[i]]
  assay <- plot_key$assay_group[[i]]
  text <- plot_key$text[[i]]
  
  sub <- results |>
    dplyr::mutate(name = stringr::str_remove(name, "pre-ti-")) |> 
    dplyr::filter(name %in% plot_order) |>
    dplyr::mutate(name = factor(name, levels = plot_order)) |>
    dplyr::arrange(name) |>
    dplyr::mutate(mark = dplyr::case_when(
      dplyr::row_number() == dplyr::n() - 1 ~ 2L,
      # second-to-last row
      (dplyr::row_number() - 1) %% 3 == 0 ~ 1L,
      # every 3rd row starting at 1
      TRUE ~ 0L
    ),
    row_num = dplyr::row_number(),
    tag_label = LETTERS[row_num]
    ) 
  
  posterior_delta1 <- sub |>
    dplyr::mutate(
      selected_plot = dplyr::case_when(
        model_type == "sigmoid" ~ posterior_delta2_lm_sigmoid_plot,
        model_type == "spline"  ~ posterior_delta2_lm_spline_plot
      )
    )
  
  posterior_delta2 <- posterior_delta1 |>
    dplyr::mutate(
      selected_plot =
        purrr::pmap(
          list(selected_plot, mark, tag_label),
          function(plot, m, tag){
            
            base_theme <- switch(
              as.character(m),
              "1" = ggplot2::theme(axis.title.x = ggplot2::element_blank()),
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
            
            add_tag(plot + base_theme, tag)
          }
        )
    )
  
  posterior_delta_main <- patchwork::wrap_plots(
    posterior_delta2 |> dplyr::pull(selected_plot),
    ncol = 3,
    byrow = TRUE
  ) +
    patchwork::plot_layout(
      guides = "collect",
      axis_titles = "collect_y",
      axes = "collect_y"
    ) &
    ggplot2::theme(legend.position = "bottom") &
    ggplot2::theme(
      plot.title = ggplot2::element_text(size = base_size * 1.6), 
      strip.text = ggplot2::element_text(size = base_size * 1.6),
      axis.title = ggplot2::element_text(size = base_size * 1.6),
      axis.text = ggplot2::element_text(size = base_size * 1.4),
      legend.title = ggplot2::element_text(size = base_size * 1.6),
      legend.text = ggplot2::element_text(size = base_size * 1.4)
    )
  
  text_tag <- dplyr::if_else(text == "main", "manuscript", "supplement")
  
  ggplot2::ggsave(
    filename = here::here(out_dir, glue::glue(
      "fig-{model_prefix}-posterior-delta-{model_type}-{assay}-{text_tag}-{reliability}.png"
    )
    ),
    plot = posterior_delta_main,
    units = "mm",
    width = 180,
    height = 180 * (7/19),
    # width = 19,
    # height = 7,
    dpi = 600
  )
  
}
