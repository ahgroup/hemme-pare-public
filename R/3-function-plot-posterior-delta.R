# robust posterior-delta plotting overrides

function_normalize_posterior_delta_data <- function(posterior_delta_data) {
  if (inherits(posterior_delta_data, "data.frame")) {
    return(tibble::as_tibble(posterior_delta_data))
  }
  
  if (is.list(posterior_delta_data) &&
      length(posterior_delta_data) == 1 &&
      inherits(posterior_delta_data[[1]], "data.frame")) {
    return(tibble::as_tibble(posterior_delta_data[[1]]))
  }
  
  if (is.list(posterior_delta_data) &&
      length(posterior_delta_data) > 0 &&
      all(purrr::map_lgl(posterior_delta_data, ~ inherits(.x, "data.frame")))) {
    return(purrr::map_dfr(posterior_delta_data, tibble::as_tibble))
  }
  
  tibble::tibble()
}

function_mark_empty_posterior_plot <- function(plot) {
  class(plot) <- c("posterior_delta_empty_plot", class(plot))
  plot
}

function_is_empty_posterior_plot <- function(plot) {
  inherits(plot, "posterior_delta_empty_plot")
}

function_plot_posterior_delta <- function(data, geom_text_size = geom_text_size) {
  posterior_tbl <- function_normalize_posterior_delta_data(data$posterior_delta_data)
  
  if (!"difference" %in% names(posterior_tbl)) {
    difference_candidates <- c(".estimate", "estimate", "value")
    detected_difference <- difference_candidates[difference_candidates %in% names(posterior_tbl)][1]
    
    if (!is.na(detected_difference)) {
      posterior_tbl <- posterior_tbl |>
        dplyr::rename(difference = dplyr::all_of(detected_difference))
    }
  }
  
  if (!"difference" %in% names(posterior_tbl)) {
    posterior_tbl <- posterior_tbl |>
      dplyr::mutate(difference = NA_real_)
  }
  
  if (!"contrast" %in% names(posterior_tbl)) {
    posterior_tbl <- posterior_tbl |>
      dplyr::mutate(contrast = NA_character_)
  }
  
  if (!"tidy_contrast" %in% names(posterior_tbl)) {
    posterior_tbl <- posterior_tbl |>
      dplyr::mutate(tidy_contrast = NA_character_)
  }
  
  posterior_tbl <- posterior_tbl |>
    dplyr::mutate(
      tidy_contrast = dplyr::coalesce(
        tidy_contrast,
        stringr::str_remove(contrast, "\\s*\\(\\d+\\)"),
        contrast
      ),
      contrast_key = stringr::str_remove(tidy_contrast, "\\s*\\(\\d+\\)")
    )
  
  metadata <- tibble::tibble(
    study = data$study,
    assay = data$assay,
    subtype = data$subtype,
    strain = data$strain,
    strain_short = data$strain_short,
    vaccine_type = data$vaccine_type,
    season = data$season,
    subtype_season = data$subtype_season
  )
  
  posterior_delta <- dplyr::bind_cols(
    metadata[rep(1, nrow(posterior_tbl)), , drop = FALSE],
    posterior_tbl
  )
  
  make_empty_plot <- function(contrast_label) {
    plot <- ggplot2::ggplot() +
      ggplot2::annotate(
        "text",
        x = 0,
        y = 0,
        label = paste0("No posterior samples for ", contrast_label),
        size = geom_text_size
      ) +
      ggplot2::coord_cartesian(xlim = c(-1, 1), ylim = c(-1, 1), expand = FALSE) +
      ggplot2::labs(
        x = "Posterior mean delta",
        y = "Count"
      ) +
      theme_ms(base_size = 10, legend_position = "bottom", legend_box = "horizontal")
    
    function_mark_empty_posterior_plot(plot)
  }
  
  make_posterior_delta_plot <- function(data_tbl, contrast_label) {
    plot_data <- data_tbl |>
      dplyr::filter(
        .data$contrast_key == contrast_label,
        !is.na(.data$difference)
      )
    
    if (nrow(plot_data) == 0) {
      return(make_empty_plot(contrast_label))
    }
    
    label_text <- contrast_label
    if (contrast_label == "Spline vs Linear" && "opt_deg_free" %in% names(plot_data)) {
      spline_df <- unique(stats::na.omit(plot_data$opt_deg_free))
      if (length(spline_df) > 0) {
        label_text <- paste0("Spline (", spline_df[1], ") vs Linear")
      }
    }
    
    x_label <- mean(plot_data$difference, na.rm = TRUE)
    if (!is.finite(x_label)) {
      x_label <- 0
    }
    
    posterior_delta_plot <- plot_data |>
      ggplot2::ggplot(ggplot2::aes(x = difference)) +
      ggplot2::geom_histogram(
        bins = 50,
        color = "white",
        fill = "red",
        alpha = 0.4
      ) +
      ggplot2::annotate(
        "text",
        x = x_label,
        y = Inf,
        label = label_text,
        vjust = 1.5,
        size = geom_text_size
      ) +
      ggplot2::labs(
        x = "Posterior mean delta",
        y = "Count"
      ) +
      theme_ms(
        base_size = 10, 
        legend_position = "bottom", 
        legend_box = "horizontal"
      ) +
      ggplot2::geom_vline(
        xintercept = 0, 
        lty = 2, 
        linewidth = 1,
        alpha = 0.8
      )
    
    return(posterior_delta_plot)
  }
  
  sigmoid_lm_posterior_delta_plot <- make_posterior_delta_plot(
    posterior_delta,
    "Sigmoid vs Linear"
  )
  
  spline_lm_posterior_delta_plot <- make_posterior_delta_plot(
    posterior_delta,
    "Spline vs Linear"
  )
  
  list(
    posterior_delta = posterior_delta,
    sigmoid_lm_posterior_delta_plot = sigmoid_lm_posterior_delta_plot,
    spline_lm_posterior_delta_plot = spline_lm_posterior_delta_plot,
    spline_df = unique(posterior_delta$opt_deg_free)
  )
}

function_plot_patchwork_posterior_delta <- function(results_grouped, model_prefix, patch_title_size, patch_caption_size) {
  has_subtype <- "subtype" %in% dplyr::group_vars(results_grouped)
  has_season_group <- "season_group2" %in% dplyr::group_vars(results_grouped)
  
  make_patchwork <- function(plot_list, layout_guides = "collect", axis_titles = "collect_y", axes = "collect_y") {
    plot_list <- purrr::discard(plot_list, function_is_empty_posterior_plot)
    plot_list <- purrr::discard(plot_list, is.null)
    
    if (length(plot_list) == 0) {
      return(NULL)
    }
    
    ncol_dynamic <- ceiling(sqrt(length(plot_list)))
    ncol_dynamic <- dplyr::if_else(ncol_dynamic > 2, 2, ncol_dynamic)
    
    patchwork::wrap_plots(plot_list, ncol = ncol_dynamic, byrow = TRUE) +
      patchwork::plot_layout(
        guides = layout_guides,
        axis_titles = axis_titles,
        axes = axes
      ) &
      ggplot2::theme(legend.position = "bottom")
  }
  
  results_grouped |>
    dplyr::arrange(season, strain) |>
    dplyr::reframe(
      tot_n = dplyr::n(),
      study2 = study |>
        stringr::str_to_lower() |>
        stringr::str_replace_all(" ", "-") |>
        stringr::str_replace_all("à", "a"),
      posterior_delta_lm_sigmoid_patchwork_plot = list(make_patchwork(posterior_delta_lm_sigmoid_plot)),
      posterior_delta_lm_spline_patchwork_plot = list(make_patchwork(posterior_delta_lm_spline_plot))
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
        stringr::str_replace_all("-{2,}", "-") |>
        stringr::str_remove("-$"),
      subtype_str = if (has_subtype) paste0(subtype, " strains") else rep("", dplyr::n()),
      
      posterior_delta_lm_sigmoid_patchwork_plot = purrr::pmap(
        list(
          posterior_delta_lm_sigmoid_patchwork_plot,
          paste0(study, ", ", assay, ", ", vaccine_type),
          subtype_str
        ),
        ~ if (is.null(..1)) {
          NULL
        } else {
          ..1 &
            patchwork::plot_annotation(
              title = ..2,
              subtitle = ..3,
              theme = ggplot2::theme(
                plot.title = ggplot2::element_text(size = patch_title_size),
                plot.subtitle = ggplot2::element_text(size = patch_title_size * 0.9)
              )
            )
        }
      ),
      posterior_delta_lm_spline_patchwork_plot = purrr::pmap(
        list(
          posterior_delta_lm_spline_patchwork_plot,
          paste0(study, ", ", assay, ", ", vaccine_type),
          subtype_str
        ),
        ~ if (is.null(..1)) {
          NULL
        } else {
          ..1 &
            patchwork::plot_annotation(
              title = ..2,
              subtitle = ..3,
              theme = ggplot2::theme(
                plot.title = ggplot2::element_text(size = patch_title_size),
                plot.subtitle = ggplot2::element_text(size = patch_title_size * 0.9)
              )
            )
        }
      )
    ) |>
    dplyr::group_by(!!!rlang::syms(dplyr::group_vars(results_grouped))) |>
    dplyr::slice_tail(n = 1) |>
    dplyr::ungroup() |>
    dplyr::arrange(!!!rlang::syms(dplyr::group_vars(results_grouped)))
}

function_plot_patchwork_posterior_delta_plots <- function(
    model_posterior_delta,
    model_prefix,
    geom_text_size,
    patch_title_size,
    patch_caption_size
) {
  results <- model_posterior_delta |>
    function_add_plot_ids(model_prefix) |>
    dplyr::rowwise() |>
    dplyr::mutate(
      posterior_delta_output = list(
        function_plot_posterior_delta(
          as.list(dplyr::pick(dplyr::everything())),
          geom_text_size = geom_text_size
        )
      ),
      posterior_delta = list(posterior_delta_output$posterior_delta),
      posterior_delta_lm_sigmoid_plot = list(
        posterior_delta_output$sigmoid_lm_posterior_delta_plot +
          ggplot2::facet_wrap( ~ subtype_season)
      ),
      posterior_delta2_lm_sigmoid_plot = list(
        posterior_delta_lm_sigmoid_plot +
          ggplot2::labs(title = paste0(study, ", ", assay, ", ", vaccine_type)) +
          ggplot2::facet_wrap( ~ subtype_season)
      ),
      posterior_delta_lm_spline_plot = list(
        posterior_delta_output$spline_lm_posterior_delta_plot +
          ggplot2::facet_wrap( ~ subtype_season)
      ),
      posterior_delta2_lm_spline_plot = list(
        posterior_delta_lm_spline_plot +
          ggplot2::labs(title = paste0(study, ", ", assay, ", ", vaccine_type)) +
          ggplot2::facet_wrap( ~ subtype_season)
      ),
      spline_df = list(posterior_delta_output$spline_df)
    ) |>
    dplyr::ungroup() |>
    dplyr::select(-posterior_delta_output)
  
  plot_groups <- function_prepare_plot_groups(results)
  results <- plot_groups$results
  
  patchwork_plots <- dplyr::bind_rows(
    function_plot_patchwork_posterior_delta(
      plot_groups$results_tot_n_1,
      model_prefix,
      patch_title_size,
      patch_caption_size
    ),
    function_plot_patchwork_posterior_delta(
      plot_groups$results_tot_n_2_6,
      model_prefix,
      patch_title_size,
      patch_caption_size
    ),
    function_plot_patchwork_posterior_delta(
      plot_groups$results_tot_n_7,
      model_prefix,
      patch_title_size,
      patch_caption_size
    )
  ) |>
    dplyr::arrange(study, name)
  
  list(
    individual_plots = results,
    patchwork_plots = patchwork_plots
  )
}
