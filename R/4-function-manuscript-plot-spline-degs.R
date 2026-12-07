function_plot_spline_degs <- function(model_summary, results_dirs, out_dir) {
  
  spline_parms <- model_summary |> 
    dplyr::filter(contrast != "Sigmoid vs Linear") |>
    dplyr::ungroup() |> 
    dplyr::mutate(
      reject_h0_1tail = dplyr::if_else(reject_h0_1tail == "*", "Yes", "No")
    )
  
  hai <- spline_parms |>
    dplyr::filter(assay == "HAI") |> 
    ggplot2::ggplot(ggplot2::aes(y = opt_deg_free, x = study, group = study))  +
    ggplot2::geom_boxplot() +
    ggplot2::geom_point(
      ggplot2::aes(color = vaccine_type, shape  = reject_h0_1tail), 
      position = ggplot2::position_jitter(width = 0.5, height = 0, seed = 1023),
      size = 4, alpha = 0.5
    ) +
    theme_ms() +
    see::scale_color_okabeito() +
    ggplot2::labs(
      x = "Study",
      y = "Optimal degrees of freedom for natural cubic spline",
      color = "Vaccine type",
      shape = expression(italic(P) * (Delta * plain(RMSE) > 0) < 0.05)
    ) 
  
  # save the plot
  ggplot2::ggsave(
    hai,
    filename = here::here(out_dir, "fig-pre-ti-spline-df-hai-supplement.png"),
    width = 16,
    height = 9,
    dpi = 600
  )
  
  non_hai <- spline_parms |>
    dplyr::filter(assay != "HAI") |>  
    ggplot2::ggplot(ggplot2::aes(y = opt_deg_free, x = study, group = study))  +
    ggplot2::geom_boxplot() +
    ggplot2::geom_point(
      ggplot2::aes(color = vaccine_type, shape  = reject_h0_1tail), 
      position = ggplot2::position_jitter(width = 0.5, height = 0, seed = 1023), 
      size = 4, alpha = 0.5
    ) +
    theme_ms() +
    see::scale_color_okabeito() +
    ggplot2::labs(
      x = "Study",
      y = "Optimal degrees of freedom for natural cubic spline",
      color = "Vaccine type",
      shape = expression(italic(P) * (Delta * plain(RMSE) > 0) < 0.05)
    ) +
    ggplot2::facet_wrap(~ assay, scales = "free_x") 
  
  # save the plot
  ggplot2::ggsave(
    non_hai,
    filename = here::here(out_dir, "fig-pre-ti-spline-df-non-hai-supplement.png"),
    width = 16,
    height = 9,
    dpi = 600
  )
  
}