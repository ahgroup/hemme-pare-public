function_table_sample_pairs <- function(pare_data_nested_reliability, results_dirs, out_dir){
  pre_post_pairs_dat <- pare_data_nested_reliability |>
    dplyr::filter(reliability == 1) |> 
    dplyr::select(data) |> 
    tidyr::unnest(data) |> 
    tidyr::drop_na(titer_increase_log2) |> 
    dplyr::group_by(study, season, assay, subtype, strain) |> 
    dplyr::distinct(season_subject_id) |> 
    dplyr::count() |> 
    dplyr::ungroup() |> 
    dplyr::mutate(
      assay_subtype = paste0(assay, "_", subtype),
    ) |> 
    dplyr::arrange(study) |> 
    dplyr::select(
      -assay, -subtype, -strain
    ) |> 
    tidyr::pivot_wider(
      names_from = assay_subtype,
      values_from = n,
      values_fn = sum
    )
  
  x <- pre_post_pairs_dat |> 
    dplyr::full_join(
      pre_post_pairs_dat |> 
        dplyr::reframe(
          study = "Overall",
          season = "-",
          dplyr::across(is.integer, ~sum(., na.rm = T))
        )) |>
    dplyr::mutate(
      dplyr::across(dplyr::everything(), as.character), # convert all columns to character
      dplyr::across(-study, ~ dplyr::if_else(is.na(.), "-", .)) # replace values
    )
  
  pre_post_pairs_tbl <- x |>
    # arrange columns
    dplyr::select(
      study,
      season,
      `HAI_A/H1N1`,
      `MN_A/H1N1`,
      `ELISA_A/H1N1`,
      `HAI_A/H3N2`,
      `MN_A/H3N2`,
      `ELISA_A/H3N2`,
      `HAI_B/Victoria`,
      `MN_B/Victoria`,
      `ELISA_B/Victoria`,
      `HAI_B/Yamagata`,
      `ELISA_B/Yamagata`,
    ) |> 
    flextable::flextable() |>
    # rename columns
    flextable::set_header_labels(
      study = "Study",
      season = "Season",
      `HAI_A/H1N1` = "HAI",
      `MN_A/H1N1` = "MN",
      `ELISA_A/H1N1` = "ELISA",
      `HAI_A/H3N2` = "HAI",
      `MN_A/H3N2` = "MN",
      `ELISA_A/H3N2` = "ELISA",
      `HAI_B/Victoria` = "HAI",
      `ELISA_B/Victoria` = "ELISA",
      `MN_B/Victoria` = "MN",
      `HAI_B/Yamagata` = "HAI",
      `ELISA_B/Yamagata` = "ELISA"
    ) |>
    
    # add spanners
    flextable::add_header_row(
      values = c("", "", "A/H1N1", "A/H3N2", "B/Victoria", "B/Yamagata"),
      colwidths = c(1, 1, 3, 3, 3, 2)
    ) |>
    
    flextable::theme_vanilla() |> 
    # apply bold styling to column labels
    flextable::bold(part = "header") |> 
    # center-align all columns
    flextable::align(align = "center", part = "all") |> 
    
    # adjust column widths
    flextable::width(j = "HAI_B/Yamagata", width = 85 / 72) |>  # width in inches
    
    # align all content to the center
    flextable::align(align = "center", part = "all")
  
  path <- here::here(out_dir, "table-sample-pairs")
  
  # save rds
  readr::write_rds(pre_post_pairs_tbl, glue::glue(path, ".rds"))
  
  # wide html/png
  tbl_html <- glue::glue(path, ".html")
  tbl_png <- glue::glue(path, ".png")

  # save flextable as an HTML
  htmltools::save_html(flextable::htmltools_value(pre_post_pairs_tbl), tbl_html)

  # capture the html as an image
  webshot2::webshot(
    tbl_html,
    tbl_png,
    vwidth = 1200, vheight = 600,
    delay = 2,
    zoom = 3
  )

  # remove html
  unlink(tbl_html)
 
  return(pre_post_pairs_tbl)
}