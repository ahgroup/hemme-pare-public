# function to plot fitted regression lines against observed data ----
function_plot_fit <- function(data, preds, cv_rmse_model_summary, lm_spline, titer_scales, reliability, geom_text_size) {
  # get observed data
  observed_data <- tibble::as_tibble(data)
  
  models_keep <- if (lm_spline) {
    c("Linear", "Natural cubic spline")
  } else {
    c("Linear", "Sigmoid")
  }
  
  # get predictions
  pred_data <- preds |>
    dplyr::mutate(
      model = factor(
        model, levels = c("Linear", "Sigmoid", "Natural cubic spline")
      ),
      dplyr::across(dplyr::where(is.character), as.factor)
    ) |>
    dplyr::filter(model %in% models_keep)
  
  # get CV RMSE and 95% CI
  subset_summary_base <- cv_rmse_model_summary |>
    dplyr::mutate(
      model == dplyr::if_else(
        stringr::str_detect(model, "Natural cubic spline"), "Natural cubic spline", model)
    )
  
  # filter by contrast
  subset_summary <- subset_summary_base |>
    dplyr::filter(model %in% models_keep)
  
  if (nrow(subset_summary) == 0) {
    subset_summary <- subset_summary_base |>
      dplyr::filter(model == "Linear")
  }
  
  opt_df <- subset_summary |>
    dplyr::pull(opt_deg_free) |>
    unique()
  
  assay_i <- observed_data |> dplyr::pull(assay) |> unique()
  
  # reliability <- as.numeric(reliability)
  
  titer_scales <- titer_scales |>
    dplyr::filter(
      assay == assay_i,
      reliability == .env$reliability
    )
  
  #i <- which(titer_scales$assay == assay_i)
  
  # x-axis scale
  if (assay_i %in% c("ELISA")) {
    x_breaks <- seq(1, 17, by = 2)
    x_labels <- round(50 * 2^x_breaks, 2)
  } else {
    x_breaks <- seq(0, 12, by = 2)
    x_labels <- round(5 * 2^x_breaks, 2) # back-transform to original scale
  }
  
  x_labels <- formatC(
    x_labels,
    format = "fg",
    digits = 2,
    drop0trailing = TRUE
  )
  
  # y-axis scale
  y_breaks <- seq(-8, 12, by = 2)
  y_labels <- round(2^y_breaks, 2)
  
  y_labels <- formatC(
    y_labels,
    format = "fg",
    digits = 2,
    drop0trailing = TRUE
  )
  
  v_start <- 1.5
  y_loc <- Inf
  
  yscale <- list(
    ## adding reference line for no titer increase (dashed line)
    ggplot2::geom_hline(
      yintercept = 0,
      color = "slategray",
      linetype = "longdash",
      linewidth = 1
    ),
    
    ## adding reference line for 4-fold titer increase (dotted line)
    ggplot2::geom_hline(
      yintercept = 2,
      color = "slategray",
      linetype = "dashed",
      linewidth = 1
    ),
    
    # setting plot scale
    ggplot2::coord_cartesian(
      # xlim = c(titer_scales$x_min[i], titer_scales$x_max[i]),
      # ylim = c(titer_scales$ti_min[i], titer_scales$ti_max[i])
      xlim = c(titer_scales$x_min, titer_scales$x_max),
      ylim = c(titer_scales$ti_min, titer_scales$ti_max)
    ),
    
    # CV RMSE for linear model
    # ggplot2::geom_text(
    shadowtext::geom_shadowtext(
      data = subset_summary |> dplyr::filter(model == "Linear"),
      ggplot2::aes(
        x = Inf,
        y = y_loc,
        color = model,
        label = stringr::str_remove(paste_cv_rmse, "CV RMSE = "),
        group = model
      ),
      vjust = v_start,
      hjust = 1,
      size = geom_text_size,
      check_overlap = TRUE,
      show.legend = FALSE,
      # fontface = "bold",
      bg.colour = "white"
    ),
    
    # CV RMSE for nonlinear model
    # ggplot2::geom_text(
    shadowtext::geom_shadowtext(
      data = subset_summary |> dplyr::filter(model != "Linear"),
      ggplot2::aes(
        x = Inf,
        y = y_loc,
        color = model,
        label = stringr::str_remove(paste_cv_rmse, "CV RMSE = "),
        group = model
      ),
      vjust = v_start + 2,
      hjust = 1,
      size = geom_text_size,
      check_overlap = TRUE,
      show.legend = FALSE,
      # fontface = "bold",
      bg.colour = "white"
    )
  )
  
  # if lm_spline is used, add DF annotation and shift n lower
  if (lm_spline) {
    yscale <- append(yscale, list(
      # add DF
      # ggplot2::geom_text(
      shadowtext::geom_shadowtext(
        data = subset_summary |>
          dplyr::filter(model == "Natural cubic spline"),
        ggplot2::aes(
          x = Inf,
          y = y_loc,
          color = model,
          label = paste("DF =", opt_deg_free),
          group = model
        ),
        vjust = v_start + 4,
        hjust = 1,
        size = geom_text_size,
        check_overlap = TRUE,
        show.legend = FALSE,
        # fontface = "bold",
        bg.colour = "white"
      )
    ))
    
    vjust_n <- v_start + 6 # push n lower
    
  } else {
    vjust_n <- v_start + 4 # keep n higher
  }
  
  # always add n count
  yscale <- append(yscale, list(
    # ggplot2::geom_text(
    shadowtext::geom_shadowtext(
      data = observed_data |> dplyr::count(),
      ggplot2::aes(
        x = Inf,
        y = y_loc,
        label = paste("n =", n)
      ),
      vjust = vjust_n,
      hjust = 1,
      size = geom_text_size,
      check_overlap = TRUE,
      show.legend = FALSE,
      # fontface = "bold",
      color = "black",
      bg.colour = "white"
    )
  ))
  
  fitted_plot <- observed_data |>
    ggplot2::ggplot(
      ggplot2::aes(x = pretiter_log2)
    ) +
    
    yscale +
    
    # add observed data ----
  ggplot2::geom_point(
    ggplot2::aes(y = titer_increase_log2
    ),
    alpha = 0.4,
    position = ggplot2::position_jitter(width = 0.1, height = 0.1, seed = 1023),
    size = 2
  ) +
    
    # add confidence interval ----
  ggplot2::geom_ribbon(
    data = pred_data,
    ggplot2::aes(
      ymin = lwr,
      ymax = upr,
      fill = model
    ),
    alpha = 0.23
  ) +
    
    # add fitted regression lines ----
  ggplot2::geom_line(
    data = pred_data,
    ggplot2::aes(
      y = fit,
      color = model,
      linetype = model
    ),
    linewidth = 1.2
  ) +
    
    # set colors for points and fitted lines 
    ggplot2::scale_color_manual(
      name = "Model",
      values = c(
        "Linear" = "#E69F00",
        "Sigmoid" = "#56B4E9",
        "Natural cubic spline" = "#009E73"
      )
    ) +
    
    # set fill for 95% CI
    ggplot2::scale_fill_manual(
      name = "Model",
      values = c(
        "Linear" = "#E69F00",
        "Sigmoid" = "#56B4E9",
        "Natural cubic spline" = "#009E73"
      )
    ) +
    
    # set linetype for fitted lines
    ggplot2::scale_linetype_manual(
      name = "Model",
      values = c(
        "Linear" = "solid",
        "Sigmoid" = "twodash",
        "Natural cubic spline" = "dotdash"
      )
    ) +
    
    ggplot2::labs(
      x = "Pre-titer",
      y = "Titer increase",
      # x = expression("Pre-titer (log"[2]*")"),
      # y = expression("Titer increase (log"[2]*")"),
      color = "Model",
      fill = "Model",
      linetype = "Model"
    ) +
    
    # specifying x axis breaks and labels manually
    ggplot2::scale_x_continuous(
      breaks = x_breaks, 
      labels = x_labels
    ) +
    
    # specifying y axis breaks and labels manually
    ggplot2::scale_y_continuous(
      breaks = y_breaks, 
      labels = y_labels
    ) +
    
    theme_ms(
      base_size = 10,
      legend_position = "bottom",
      legend_box = "horizontal"
    ) +
    
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90))
  
  return(fitted_plot)
}

function_patchwork_plot_fitted <- function(results_grouped, model_prefix, patch_title_size, patch_caption_size) {
  # check if 'subtype' is in the grouping variables
  has_subtype <- "subtype" %in% dplyr::group_vars(results_grouped)
  has_season_group <- "season_group2" %in% dplyr::group_vars(results_grouped)
  
  make_patchwork <- function(plot_list, ncol_dynamic, layout_guides = "collect", axis_titles = "collect_y", axes = "collect_y") {
    patchwork::wrap_plots(plot_list, ncol = ncol_dynamic, byrow = TRUE) +
      patchwork::plot_layout(
        guides = layout_guides,
        axis_titles = axis_titles,
        axes = axes
      ) &
      ggplot2::theme(legend.position = "bottom") &
      ggplot2::theme(
        legend.key.width = ggplot2::unit(15, "mm"),
        legend.key.height = ggplot2::unit(5, "mm")
      )
  }
  
  results_grouped |>
    dplyr::arrange(season, strain) |>
    dplyr::reframe(
      tot_n = dplyr::n(),
      study2 = study |> stringr::str_to_lower() |>
        stringr::str_replace_all(" ", "-") |>
        stringr::str_replace_all("à", "a"),
      ncol_dynamic = ceiling(sqrt(dplyr::n())),
      ncol_dynamic = dplyr::if_else(ncol_dynamic > 2, 2, ncol_dynamic),
      fitted_lm_spline_patchwork_plot = list(make_patchwork(fitted_lm_spline_plot, ncol_dynamic)),
      fitted_lm_sigmoid_patchwork_plot = list(make_patchwork(fitted_lm_sigmoid_plot, ncol_dynamic))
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
      subtype_str = if (has_subtype) paste0(subtype, " strains") else rep("", dplyr::n()),
      
      fitted_lm_spline_patchwork_plot = purrr::pmap(
        list(
          fitted_lm_spline_patchwork_plot,
          paste0(study, ", ", assay, ", ", vaccine_type),
          subtype_str
        ),
        ~ ..1 &
          patchwork::plot_annotation(
            title = ..2,
            subtitle = ..3,
            # caption = paste(
            #   "DF is the degrees of freedom for the natural cubic spline."
            # ),
            theme = ggplot2::theme(
              plot.title = ggplot2::element_text(size = patch_title_size),
              plot.subtitle = ggplot2::element_text(size = patch_title_size * 0.9),
              plot.caption = ggplot2::element_text(size = patch_caption_size * 0.9)
            )
          )
      ),
      fitted_lm_sigmoid_patchwork_plot = purrr::pmap(
        list(
          fitted_lm_sigmoid_patchwork_plot,
          paste0(study, ", ", assay, ", ", vaccine_type),
          subtype_str
        ),
        ~ ..1 &
          patchwork::plot_annotation(
            title = ..2,
            subtitle = ..3,
            theme = ggplot2::theme(
              plot.title = ggplot2::element_text(size = patch_title_size),
              plot.subtitle = ggplot2::element_text(size = patch_title_size * 0.9),
              plot.caption = ggplot2::element_text(size = patch_caption_size * 0.9)
            )
          )
      )
    ) |>
    dplyr::group_by(!!!rlang::syms(dplyr::group_vars(results_grouped))) |>
    dplyr::slice_tail(n = 1) |>
    dplyr::ungroup() |>
    dplyr::arrange(!!!rlang::syms(dplyr::group_vars(results_grouped)))
}

function_plot_patchwork_fitted_plots <- function(
    data_preds,
    model_prefix,
    titer_scales,
    reliability,
    geom_text_size,
    patch_title_size,
    patch_caption_size
) {
  results <- data_preds |>
    function_add_plot_ids(model_prefix) |>
    dplyr::rowwise() |>
    dplyr::mutate(
      fitted_lm_spline_plot = 
        list(
          function_plot_fit(
            data = data,
            preds = preds,
            cv_rmse_model_summary = cv_rmse_model_summary,
            lm_spline = TRUE,
            titer_scales = titer_scales,
            reliability = reliability,
            geom_text_size = geom_text_size 
          ) +
            # ggplot2::facet_wrap(subtype_season ~ strain_short)
            ggplot2::facet_wrap( ~ subtype_season)
          
        ),
      fitted2_lm_spline_plot = list(
        fitted_lm_spline_plot +
          ggplot2::labs(title = paste0(study, ", ", assay, ", ", vaccine_type)) +
          # ggplot2::facet_wrap(subtype_season ~ strain_short)
          ggplot2::facet_wrap( ~ subtype_season)
      ),
      fitted_lm_sigmoid_plot = list(
        function_plot_fit(
          data = data,
          preds = preds,
          cv_rmse_model_summary = cv_rmse_model_summary,
          lm_spline = FALSE,
          titer_scales = titer_scales,
          reliability = reliability,
          geom_text_size = geom_text_size 
        ) +
          # ggplot2::facet_wrap(subtype_season ~ strain_short)
          ggplot2::facet_wrap( ~ subtype_season)
      ),
      fitted2_lm_sigmoid_plot = list(
        fitted_lm_sigmoid_plot +
          ggplot2::labs(title = paste0(study, ", ", assay, ", ", vaccine_type)) +
          # ggplot2::facet_wrap(subtype_season ~ strain_short)
          ggplot2::facet_wrap( ~ subtype_season))
      
    ) |>
    dplyr::ungroup()
  
  plot_groups <- function_prepare_plot_groups(results)
  results <- plot_groups$results 
  
  patchwork_plots <- dplyr::bind_rows(
    function_patchwork_plot_fitted(plot_groups$results_tot_n_1, model_prefix, patch_title_size, patch_caption_size),
    function_patchwork_plot_fitted(plot_groups$results_tot_n_2_6, model_prefix, patch_title_size, patch_caption_size),
    function_patchwork_plot_fitted(plot_groups$results_tot_n_7, model_prefix, patch_title_size, patch_caption_size)
  ) |> 
    dplyr::arrange(study, name)
  
  return(
    list(
      individual_plots = results,
      patchwork_plots = patchwork_plots
    )
  )
}

