function_dirs_create_results <- function(pare_data) {
  
  results_root <- "results"
  
  top_levels <- c("figures", "csv-tables", "output", "large-files", "manuscript")
  
  # function to create folders
  create_path_function <- function(folderpath) {
    # check if the folder exists, create it if it doesn't
    if (!dir.exists(folderpath)) {
      dir.create(folderpath, recursive = TRUE) # recursive = TRUE creates parent folders if they don't exist
    }
  }
  
  for (tl in top_levels) {
    base_path <- file.path(results_root, tl)
    
    create_path_function(file.path(base_path))
    
  }
  
  # ---- create study table ----

  study_table <- pare_data |> 
    dplyr::distinct(study, assay) |> 
    dplyr::mutate(
      study2 = study |>
        stringr::str_to_lower() |>
        stringr::str_replace_all("_", "-") |>
        stringr::str_replace_all(" ", "-") |>
        stringr::str_replace_all("/", "-") |>
        stringr::str_remove_all("\\(") |>
        stringr::str_remove_all("\\)") |>
        stringr::str_replace_all("à", "a"),
      assay_tag  = dplyr::if_else(assay == "HAI", "hai", "non-hai")
    ) |>
    dplyr::distinct(study2, assay_tag) |>
    dplyr::select(study2, assay_tag)
  
  # ---- cv rmse plot grid (no comparisons) ----
  
  cv_plot_grid <- tidyr::crossing(
    study_table,
    plot_type = c("cv-rmse-plots", "distribution-plots")
  ) |>
    dplyr::mutate(
      full_path = stringr::str_c(
        plot_type, assay_tag, study2,
        sep = "/"
      )
    )
  
  # ----  comparison grid (adds model comparison level) ----
  
  comparison_plot_grid <- tidyr::crossing(
    study_table,
    plot_type = c("posterior-delta-plots", "fitted-plots"),
    comparison = c(
      "linear-sigmoid-comparison",
      "linear-spline-comparison"
    )
  ) |>
    dplyr::mutate(
      full_path = stringr::str_c(
        plot_type, comparison,  assay_tag, study2,
        sep = "/"
      )
    )
  
  # ---- combine all paths ----
  
  results_paths <- dplyr::bind_rows(
    cv_plot_grid,
    comparison_plot_grid
  )
  
  # ---- create directories ----
  
  purrr::walk(
    results_paths$full_path,
    function(path_i) {
      create_path_function(
        here::here("results", "figures", path_i)
      )
    }
  )
  
}
