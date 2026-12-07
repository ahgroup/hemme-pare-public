function_table_strains <- function(pare_data, results_dirs, out_dir) {
  
  # lists seasons, assay, and strains by subtype/lineage
  strain_season_dat <- pare_data |> 
    dplyr::group_by(study) |> 
    dplyr::reframe(
      seasons = stringr::str_c(unique(na.omit(season)), collapse = ", "),
      assays = stringr::str_c(unique(na.omit(assay)), collapse = ", "),
      h1_strains = stringr::str_c(unique(na.omit(strain[subtype == "A/H1N1"])), collapse = ", "),
      h3_strains = stringr::str_c(unique(na.omit(strain[subtype == "A/H3N2"])), collapse = ", "),
      b_vic_strains = stringr::str_c(unique(na.omit(strain[subtype == "B/Victoria"])), collapse = ", "),
      b_yam_strains = stringr::str_c(unique(na.omit(strain[subtype == "B/Yamagata"])), collapse = ", ")
    ) |> 
    dplyr::mutate(
      dplyr::across(c(h1_strains:b_yam_strains), ~ stringr::str_remove_all(., "H1N1/|H5N1/|H3N2/")),
      dplyr::across(dplyr::everything(), ~ stringr::str_replace_all(., "^$", "-"))
    ) 
  
  strains_tbl <- strain_season_dat |> 
    dplyr::select(study, h1_strains:b_yam_strains) |> 
    flextable::flextable() |> 
    # Set column labels
    flextable::set_header_labels(
      study = "Study",
      h1_strains = "A/H1N1",
      h3_strains = "A/H3N2",
      b_vic_strains = "B/Victoria",
      b_yam_strains = "B/Yamagata"
    ) |> 
    flextable::theme_vanilla() |> 
    # apply bold styling to column labels
    flextable::bold(part = "header") |> 
    # center-align all columns
    flextable::align(align = "center", part = "all")
  
  path <- here::here(out_dir, "table-study-strains")
  
  # save rds
  readr::write_rds(strains_tbl, glue::glue(path, ".rds"))
  
  # wide html/png
  tbl_html <- glue::glue(path, ".html")
  tbl_png  <- glue::glue(path, ".png")

  # save flextable as an HTML file
  htmltools::save_html(flextable::htmltools_value(strains_tbl), tbl_html)

  # capture the HTML as an image (e.g., PNG format)
  webshot2::webshot(
    tbl_html,
    tbl_png,
    vwidth = 1000,
    vheight = 800,
    delay = 2,
    zoom = 3
  )

  # cleanup (optional)
  unlink(tbl_html)
  
  return(strains_tbl)
  
}