function_plot_distribution <- function(pare_data, strain_data, results_dirs) {
  
  dat <- pare_data |> 
    tidyr::drop_na(titer_increase_log2) |> 
    tidyr::pivot_longer(
      c(pretiter_log2, posttiter_log2, titer_increase_log2),
      names_to = "variable",
      values_to = "value"
    ) |> 
    dplyr::mutate(
      variable = factor(
        variable,
        levels = c("pretiter_log2", "posttiter_log2", "titer_increase_log2"),
        labels = c("Pre-titer", "Post-titer", "Titer Increase")
      ),
      # strain_short = factor(strain_short, levels = strain_data$strain_short)
    ) |> 
    dplyr::arrange(strain)
  
  plots <- dat |>
    dplyr::group_by(study, vaccine_type, assay, subtype) |>
    dplyr::group_map(~ {
      
      # extract group labels from `.y`
      study_name <- .y$study
      vaccine_name <- .y$vaccine_type
      assay_name <- .y$assay
      subtype_name <- .y$subtype
      study_dir <- study_name |>
        stringr::str_to_lower() |>
        stringr::str_replace_all("/", "-") |>
        stringr::str_replace_all(" ", "-") |>
        stringr::str_replace_all("à", "a")
      
      assay_dir <- dplyr::if_else(assay_name == "HAI", "hai", "non-hai")
      
      path <- paste(study_name, assay_name, vaccine_name, subtype_name, sep = "-") |>
        stringr::str_to_lower() |>
        stringr::str_replace_all("/", "-") |>
        stringr::str_replace_all(" ", "-") |>
        stringr::str_replace_all("à", "a")
      
      p <- ggplot2::ggplot(
        data = .x,
        ggplot2::aes(
          x = season,
          y = value, 
          color = strain
        )
      ) +
        
        ggplot2::geom_violin() +
        
        ggplot2::geom_point(
          ggplot2::aes(
            group = interaction(season, strain), 
            color = strain
          ),
          alpha = 0.15,
          position = ggplot2::position_jitter(width = 0.1, height = 0)
        ) +
        
        ggplot2::geom_boxplot(width = 0.1, alpha = 0) +
        
        # add geometric mean titer point
        ggplot2::stat_summary(
          ggplot2::aes(
            x = season, 
            group = interaction(season, strain), 
            fill = strain
            ),
          fun = mean, 
          geom = "point",
          shape = 23,
          size = 3,
          color = "white"
        ) +
        
        ggplot2::labs(
          title = paste0(study_name, ", ", vaccine_name, " (", assay_name, ")"),
          subtitle = paste(subtype_name, "strains"),
          x = NULL,
          y = expression("Titer (log"[2]*")"),
          color = "Strain",
          fill = "Strain"
        ) +
        
        theme_ms(base_size = 9) +
        
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90)) +
        see::scale_color_okabeito() +
        see::scale_fill_okabeito() +
        ggplot2::facet_wrap( ~ variable, ncol = 3) +
        
        ggplot2::guides(
          shape = "none",
          fill = "none",
          color = ggplot2::guide_legend(
            ncol = 3,
            order = 1,
            title.position = "top",
            direction = "horizontal",
            legend.key.spacing.y = 0.5
          )
        )
      
      # save plot
      ggplot2::ggsave(
        filename = paste0(
          here::here(
            "results/figures", 
            glue::glue("distribution-plots/{assay_dir}/{study_dir}/")
          ),
          "distribution-plot-", path, ".png"
        ),
        plot = p,
        units = "mm",
        width = 200,
        height = 180 * (10/21),
        # width = 21,
        # height = 10,
        dpi = 600
      )
      
    })
  
}
