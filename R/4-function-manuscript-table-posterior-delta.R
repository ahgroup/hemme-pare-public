function_manuscript_posterior_delta_table <- function(result, table_posterior_rmse, plot_key, results_dirs, out_dir, reliability) {
  
  all_plot_keys <- plot_key |>
    tidyr::unnest(data) |> 
    dplyr::pull(index) |>
    unique()
  
  sub <- result |> 
    dplyr::select(-data, -model) |> 
    dplyr::filter(index  %in% all_plot_keys) |> 
    dplyr::mutate(index = factor(index, level = all_plot_keys)) |> 
    dplyr::arrange(index) 
  
  sub_delta <- dplyr::left_join(sub, table_posterior_rmse,  by = c(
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
    )

  
  sub_delta_table <- sub_delta |> 
    dplyr::select(
      Study, Assay, 
      Subtype, Season, 
      `Vaccine type`,
      dplyr::contains("95% CrI"), 
      `Optimal NCS DF`, 
      dplyr::contains("Probability")
      ) |> 
    flextable::flextable() |>
    flextable::theme_vanilla() |>
    # apply bold styling to column labels
    flextable::bold(part = "header") |>
    # center-align all columns
    flextable::align(align = "center", part = "all") 
  
  path <- here::here(out_dir, paste0("table-pre-ti-posterior-delta-supplement-", reliability))
  
  # save rds
  readr::write_rds(sub_delta_table, glue::glue(path, ".rds"))
  
  # wide html/png
  tbl_html <- glue::glue(path, ".html")
  tbl_png <- glue::glue(path, ".png")

  htmltools::save_html(flextable::htmltools_value(sub_delta_table), tbl_html)

  # capture the HTML as an image (e.g., PNG format)
  webshot2::webshot(
    tbl_html,
    tbl_png,
    vwidth = 1000,
    vheight = 800,
    delay = 2,
    zoom = 3
  )

  # cleanup
  unlink(tbl_html)
  
  return(sub_delta_table)
  
}