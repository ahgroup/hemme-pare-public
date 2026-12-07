function_nest_model_cv_rmses <- function(model_cv_rmses) {
  nested_model_cv_rmses <- model_cv_rmses |>
    dplyr::nest_by(
      study,
      assay,
      subtype_season,
      subtype,
      strain,
      # strain_short,
      season,
      vaccine_type
    ) |>
    dplyr::mutate(
      name = paste0(
        study,
        "-",
        assay,
        "-",
        strain,
        "-",
        season,
        "-",
        vaccine_type
      ) |>
        stringr::str_to_lower() |>
        stringr::str_replace_all("/", "-") |>
        stringr::str_replace_all(" ", "-") |>
        stringr::str_replace_all("à", "a"),
      .before = 1
    ) |>
    dplyr::ungroup() |>
    dplyr::rename(model_cv_rmses_data = data) |>
    dplyr::mutate(
      model_cv_rmses_data = purrr::map2(
        model_cv_rmses_data,
        study,
        ~ dplyr::mutate(.x, study = .y, .before = 1)
      ),
      model_cv_rmses_data = purrr::map2(
        model_cv_rmses_data,
        season,
        ~ dplyr::mutate(.x, season = .y, .before = 2)
      ),
      model_cv_rmses_data = purrr::map2(
        model_cv_rmses_data,
        subtype_season,
        ~ dplyr::mutate(.x, subtype_season = .y, .before = 3)
      ),
      model_cv_rmses_data = purrr::map2(
        model_cv_rmses_data,
        assay,
        ~ dplyr::mutate(.x, assay = .y, .before = 4)
      ),
      model_cv_rmses_data = purrr::map2(
        model_cv_rmses_data,
        subtype,
        ~ dplyr::mutate(.x, subtype = .y, .before = 5)
      ),
      model_cv_rmses_data = purrr::map2(
        model_cv_rmses_data,
        strain,
        ~ dplyr::mutate(.x, strain = .y, .before = 6)
      ),
      # model_cv_rmses_data = purrr::map2(
      #   model_cv_rmses_data,
      #   strain_short,
      #   ~ dplyr::mutate(.x, strain_short = .y, .before = 7)
      # ),
      model_cv_rmses_data = purrr::map2(
        model_cv_rmses_data,
        vaccine_type,
        ~ dplyr::mutate(.x, vaccine_type = .y, .before = 8)
      )
    ) |>
    dplyr::arrange(study, assay, subtype, strain, season, vaccine_type)
  
  return(nested_model_cv_rmses)
}

# function to plot all cv rmse from each model with tuning----
function_plot_cv_rmse <- function(model_cv_rmses_data) {
  subset_rmse <- model_cv_rmses_data |>
    purrr::map_df(~ .x |> tibble::as_tibble())

  # set bounds for plot 
  max_x_value <- 1.5 *
    mean(subset_rmse |> dplyr::filter(opt_df == "Yes") |> dplyr::pull(mean))

  min_x_value <- mean(
    subset_rmse |> dplyr::filter(opt_df == "Yes") |> dplyr::pull(mean)
  ) /
    1.5

  rmse_plot <- subset_rmse |>
    ggplot2::ggplot(
      ggplot2::aes(
        x = mean,
        y = wflow_id,
        color = model,
        shape = opt_df
      )
    ) +

    # add points
    ggplot2::geom_point(size = 2) +

    # add 95% confidence intervals
    ggplot2::geom_errorbar(
      ggplot2::aes(
        xmin = mean - (1.96 * std_err),
        xmax = mean + (1.96 * std_err)
      ),
      width = 0.2,
      linewidth = 1,
      alpha = 0.75
    ) +

    ggplot2::labs(
      y = "Model",
      x = "CV RMSE",
      shape = "Optimal DF for NCS"
    ) +

    ggplot2::scale_color_manual(
      name = "Model",
      values = c(
        "Linear" = "#E69F00",
        "Sigmoid" = "#56B4E9",
        "Natural cubic spline" = "#009E73"
      )
    ) +

    ggplot2::scale_shape_manual(
      values = c("Yes" = 17, "No" = 16),
      breaks = "Yes" # removes "No" from the legend
    ) +

    ggplot2::coord_cartesian(xlim = c(min_x_value, max_x_value)) +

    ggplot2::scale_x_continuous(expand = c(0, 0)) +

    ggplot2::guides(
      color = ggplot2::guide_legend(order = 1, ncol = 3),
      shape = ggplot2::guide_legend(order = 2)
    ) +

    theme_ms(
      base_size = 10,
      legend_position = "bottom",
      legend_box = "vertical"
    )

  return(rmse_plot)
}


function_patchwork_plot_cv_rmse <- function(
  results_grouped,
  model_prefix,
  patch_title_size,
  patch_caption_size
) {
  # check if 'subtype' is in the grouping variables
  has_subtype <- "subtype" %in% dplyr::group_vars(results_grouped)
  has_season_group <- "season_group2" %in% dplyr::group_vars(results_grouped)

  results_grouped |>
    dplyr::arrange(season, strain) |>
    dplyr::reframe(
      tot_n = dplyr::n(),
      study2 = study |>
        stringr::str_to_lower() |>
        stringr::str_replace_all(" ", "-") |>
        stringr::str_replace_all("à", "a"),
      ncol_dynamic = ceiling(sqrt(dplyr::n())),
      ncol_dynamic = dplyr::if_else(ncol_dynamic > 2, 2, ncol_dynamic),
      cv_rmse_patchwork_plot = list(
        patchwork::wrap_plots(cv_rmse_plot, ncol = ncol_dynamic, byrow = TRUE) +
          patchwork::plot_layout(
            guides = "collect",
            axes = "collect",
            axis_titles = "collect"
          ) &
          ggplot2::theme(
            legend.position = "bottom",
            legend.box = "vertical"
          )
      )
    ) |>
    dplyr::mutate(
      name = paste(
        model_prefix,
        study,
        assay,
        vaccine_type,
        if (has_subtype) subtype else rep("", dplyr::n()),
        if (has_season_group) season_group2 else rep("", dplyr::n()),
        sep = "-"
      ) |>
        stringr::str_to_lower() |>
        stringr::str_replace_all("/", "-") |>
        stringr::str_replace_all(" ", "-") |>
        stringr::str_replace_all("à", "a") |>
        stringr::str_replace_all("-{2,}", "-") |> # clean up any double dashes
        stringr::str_remove("-$"), # clean up trailing dash if it exists
      subtype_str = if (has_subtype) {
        paste0(subtype, " strains")
      } else {
        rep("", dplyr::n())
      },

      cv_rmse_patchwork_plot = purrr::pmap(
        list(
          cv_rmse_patchwork_plot,
          paste0(study, ", ", assay, ", ", vaccine_type),
          subtype_str
        ),
        ~ ..1 &
          patchwork::plot_annotation(
            title = ..2,
            subtitle = ..3,
            theme = ggplot2::theme(
              plot.title = ggplot2::element_text(size = patch_title_size),
              plot.subtitle = ggplot2::element_text(size = patch_title_size * 0.9)
            )
          )
      )
    ) |>
    dplyr::group_by(!!!rlang::syms(dplyr::group_vars(results_grouped))) |>
    dplyr::slice_tail(n = 1) |>
    dplyr::ungroup() |>
    dplyr::arrange(!!!rlang::syms(dplyr::group_vars(results_grouped)))
}

function_plot_patchwork_cv_rmse_plots <- function(
  model_cv_rmses,
  model_prefix,
  patch_title_size,
  patch_caption_size
) {
  results <- model_cv_rmses |>
    function_add_plot_ids(model_prefix) |>
    dplyr::rowwise() |>
    dplyr::mutate(
      cv_rmse_plot = list(
        function_plot_cv_rmse(
          model_cv_rmses_data = as.list(dplyr::pick(model_cv_rmses_data))) +
          ggplot2::facet_wrap( ~ subtype_season)
      )
    ) |>
    dplyr::ungroup()

  plot_groups <- function_prepare_plot_groups(results)
  results <- plot_groups$results

  patchwork_plots <- dplyr::bind_rows(
    function_patchwork_plot_cv_rmse(
      plot_groups$results_tot_n_1,
      model_prefix,
      patch_title_size,
      patch_caption_size
    ),
    function_patchwork_plot_cv_rmse(
      plot_groups$results_tot_n_2_6,
      model_prefix,
      patch_title_size,
      patch_caption_size
    ),
    function_patchwork_plot_cv_rmse(
      plot_groups$results_tot_n_7,
      model_prefix,
      patch_title_size,
      patch_caption_size
    )
  ) |>
    dplyr::arrange(study, name)

  return(
    list(
      individual_plots = results,
      patchwork_plots = patchwork_plots
    )
  )
}
