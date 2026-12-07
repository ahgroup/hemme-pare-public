# helpers for plot pipelines ----
function_add_plot_ids <- function(results, model_prefix) {
  if (!"name" %in% names(results)) {
    results <- results |>
      dplyr::mutate(
        name = paste0(study, "-", assay, "-", strain, "-", season, "-", vaccine_type) |>
          stringr::str_to_lower() |>
          stringr::str_replace_all("/", "-") |>
          stringr::str_replace_all(" ", "-") |>
          stringr::str_replace_all("à", "a")
      )
  }
  
  results |>
    dplyr::mutate(
      name = stringr::str_replace_all(name, "à", "a"),
      name = dplyr::if_else(
        stringr::str_starts(name, paste0(model_prefix, "-")),
        name,
        paste0(model_prefix, "-", name)
      ),
      study2 = study |>
        stringr::str_to_lower() |>
        stringr::str_replace_all("/", "-") |>
        stringr::str_replace_all(" ", "-") |>
        stringr::str_replace_all("à", "a")
    )
}

function_prepare_plot_groups <- function(results) {
  remove_y_axis <- function(results) {
    # identify columns ending in '_plot'
    plot_cols <- names(results)[stringr::str_ends(names(results), "_plot")]
    
    results |>
      dplyr::mutate(row_id = dplyr::row_number()) |>
      dplyr::mutate(
        dplyr::across(
          dplyr::all_of(plot_cols),
          ~ purrr::map2(.x, row_id, \(plot, id) {
            if (id %% 2 == 0) {
              plot + ggplot2::theme(
                axis.title.y = ggplot2::element_blank(),
                axis.text.y  = ggplot2::element_blank()
              )
            } else {
              plot
            }
          })
        )
      ) |>
      dplyr::select(-row_id)
  }
  
  results <- results |>
    dplyr::group_by(study, assay, subtype, vaccine_type) |>
    dplyr::mutate(tot_n = dplyr::n()) |>
    dplyr::arrange(season, strain) |>
    dplyr::ungroup()
  
  results_tot_n_1 <- results |>
    dplyr::filter(tot_n == 1 | study == "SysFlu") |>
    dplyr::group_by(study, assay, vaccine_type) |>
    remove_y_axis()
  
  results_tot_n_2_6 <- results |>
    dplyr::filter(tot_n > 1 & tot_n < 7 & study != "SysFlu") |>
    dplyr::group_by(study, assay, subtype, vaccine_type) |>
    remove_y_axis()
  
  results_tot_n_7 <- results |>
    dplyr::filter(tot_n >= 7) |>
    dplyr::mutate(
      season_start = as.numeric(stringr::str_sub(season, 1, 4)), # extract "YYYY"
      season_group = dplyr::if_else(season_start <= median(season_start), "a", "b"),
      season_group = dplyr::if_else(
        vaccine_type == "HD-IIV" & subtype == "B/Victoria" & season == "2019-20",
        "a", season_group
      )
    ) |>
    dplyr::group_by(study, assay, subtype, vaccine_type, season_group) |>
    dplyr::mutate(
      season_group2 = paste0(min(season_start), "-", max(season_start))
    ) |>
    dplyr::group_by(study, assay, subtype, vaccine_type, season_group2) |>
    remove_y_axis()
  
  return(
    list(
      results = results,
      results_tot_n_1 = results_tot_n_1,
      results_tot_n_2_6 = results_tot_n_2_6,
      results_tot_n_7 = results_tot_n_7
    )
  )
}

# save functions ----
safe_ggsave <- purrr::safely(
  function(filename, plot, width, height, units, dpi) {
    ggplot2::ggsave(
      filename = filename,
      plot = plot,
      units = units,
      width = width,
      height = height,
      dpi = dpi
    )
  })

save_patchwork_plots <- function(patchwork_plots, reliability) {
  
  purrr::walk(unique(patchwork_plots$study2), function(study_i) {
    # filter the data for the current study
    study_data <- patchwork_plots |>
      dplyr::filter(study2 == study_i)
    
    # for each name in the current study, calculate the plot width and height
    purrr::walk(study_data$name, function(plot_name) {
      # for each name in the current study, calculate the plot width and height
      # extract the assay corresponding to the current plot_name
      assay_name <- study_data |>
        dplyr::filter(name == plot_name) |>
        dplyr::distinct(assay) |>
        dplyr::pull(assay)
      
      # convert assay to directory label
      assay_dir <- dplyr::if_else(
        assay_name == "HAI",
        "hai",
        "non-hai"
      )
      
      # compute plot height based on the total number of samples in the study
      height_factor <- 140
      plot_height <- ceiling(study_data |>
                               dplyr::filter(name == plot_name) |>
                               dplyr::pull(tot_n) / 2) * height_factor
      
      # compute plot width based on the total number of samples
      plot_width <- dplyr::if_else(
        (study_data |>
           dplyr::filter(name == plot_name) |>
           dplyr::pull(tot_n)) <= 2,
        180, 225
      )
      
      # select the plot and name for the current study and plot_name
      plot_data_long <- study_data |>
        dplyr::filter(name == plot_name) |>
        dplyr::select(
          name,
          dplyr::ends_with("_patchwork_plot")
        ) |>
        tidyr::pivot_longer(
          cols = dplyr::ends_with("_patchwork_plot"),
          names_to = "plot_type",
          values_to = "plot"
        ) |> 
        dplyr::mutate(
          plot_type = stringr::str_remove(plot_type, "_patchwork_plot"),
          mods = dplyr::case_when(
            stringr::str_detect(plot_type, "lm_sigmoid|lm_spline") ~ stringr::str_extract(plot_type, "lm_sigmoid|lm_spline"),
            TRUE ~ NA
          ),
          plot_type_clean = dplyr::case_when(
            stringr::str_detect(plot_type, "fitted") ~ "fitted",
            stringr::str_detect(plot_type, "cv_rmse")  ~ "cv-rmse",
            stringr::str_detect(plot_type, "posterior_delta")  ~ "posterior-delta"
          ),
          plot_contrast = dplyr::case_when(
            stringr::str_detect(plot_type, "lm_sigmoid") ~ "linear-sigmoid-comparison",
            stringr::str_detect(plot_type, "lm_spline")  ~ "linear-spline-comparison",
            TRUE ~ NA
          ),
          
          file_name = dplyr::if_else(
            is.na(mods),
            stringr::str_replace_all(paste0(plot_type_clean, "-", name, "-patchwork"), "_", "-"),
            stringr::str_replace_all(paste0(plot_type_clean, "-", name,"-", mods, "-patchwork"), "_", "-")
          ),
          
          file_path = dplyr::if_else(
            is.na(plot_contrast),
            here::here("results/figures", 
                       glue::glue("{plot_type_clean}-plots/{assay_dir}/{study_i}/{file_name}-{reliability}.png")),
            here::here("results/figures", 
                       glue::glue("{plot_type_clean}-plots/{plot_contrast}/{assay_dir}/{study_i}/{file_name}-{reliability}.png"))
          )
        )
      
      plot_data_long |>
        dplyr::filter(!purrr::map_lgl(plot, is.null)) |> # filter out NULL plots
        purrr::pwalk(function(file_path, plot, ...) {
          safe_ggsave(
            filename = file_path,
            plot = plot,
            units = "mm",
            width = plot_width,
            height = plot_height,
            dpi = 600
          )
        })
    })
  })
}

# helper function to add tags to plots
add_tag <- function(plot, tag) {
  label_data <- tibble::tibble(
    x = -Inf,
    y = Inf,
    label = tag
  )
  
  tagged <- plot +
    shadowtext::geom_shadowtext(
      data = label_data,
      mapping = ggplot2::aes(
        x = x,
        y = y,
        label = label
      ),
      hjust = -1.4,
      vjust = 1.5,
      size = 4,
      fontface = "bold",
      bg.colour = "white",
      inherit.aes = FALSE,
      show.legend = FALSE
    ) +
    ggplot2::annotate(
      "text",
      x = -Inf, y = Inf,
      label = tag,
      hjust = -1.4,
      vjust = 1.5,
      size = 4,
      fontface = "bold"
    ) 
  
  return(tagged)
}