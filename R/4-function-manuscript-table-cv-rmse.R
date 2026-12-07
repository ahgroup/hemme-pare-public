function_manuscript_cv_rmse_table <- function(result, cv_rmse_summary_table, plot_key, results_dirs, out_dir, reliability) {
  
  all_plot_keys <- plot_key |>
    tidyr::unnest(data) |> 
    dplyr::pull(index) |>
    unique()
  
  sub <- result |> 
    dplyr::select(-data, -model) |> 
    dplyr::filter(index  %in% all_plot_keys) |> 
    dplyr::mutate(index = factor(index, level = all_plot_keys)) |> 
    dplyr::arrange(index) 
  
  sub_cv <- dplyr::left_join(sub, cv_rmse_summary_table,  by = c(
    "study" = "Study",
    "assay" = "Assay",
    "subtype" = "Subtype",
    "strain" = "Strain",
    "vaccine_type" = "Vaccine type",
    "season" = "Season"
  )) |> 
    dplyr::rename(
      "Study" = "study",
      "Assay" = "assay",
      "Subtype" = "subtype",
      "Strain" = "strain",
      "Vaccine type" = "vaccine_type",
      "Season" = "season"
    ) |>
    dplyr::rename_with(
      ~ stringr::str_remove(.x, "estimate_")
    )

  sub_cv_table <- sub_cv |> 
    dplyr::select(
      Study,
      Assay,
      Subtype,
      Strain,
      `Vaccine type`,
      Season,
      Linear,
      Sigmoid, 
      dplyr::contains("NCS ")
    ) |> 
    dplyr::select(-dplyr::contains("n_NCS")) |> 
    flextable::flextable() |>
    flextable::theme_vanilla() |>
    # apply bold styling to column labels
    flextable::bold(part = "header") |>
    # center-align all columns
    flextable::align(align = "center", part = "all") 
  
  path <- here::here(out_dir, paste0("table-pre-ti-cv-rmse-table-supplement-", reliability))
  
  # save rds
  readr::write_rds(sub_cv_table, glue::glue(path, ".rds"))
  
  # wide html/png
  tbl_html <- glue::glue(path, ".html")
  tbl_png <- glue::glue(path, ".png")

  htmltools::save_html(flextable::htmltools_value(sub_cv_table), tbl_html)

  # capture the html as an image
  webshot2::webshot(
    tbl_html,
    tbl_png,
    vwidth = 1100,
    vheight = 800,
    delay = 2,
    zoom = 3
  )

  # remove html
  unlink(tbl_html)
  
  return(sub_cv_table)
  
}