function_table_sigmoid_parameter <- function(plot_key, ti_tidy, ti_model_summary, model_prefix, results_dirs, out_dir, reliability) {
  
  ids <- plot_key |> 
    tidyr::unnest(data) |>
    dplyr::pull(name) |>  
    unique()
  
  ti_tidy <- ti_tidy |>
    dplyr::filter(
      model == "Sigmoid"
    ) |> 
    dplyr::select(model:estimate, path:subtype_season, nobs) |> 
    tidyr::pivot_wider(values_from = estimate, names_from = term) |> 
    dplyr::relocate(a:d, .after = model) |> 
    dplyr::mutate(
      dplyr::across(a:d, \(x) round(x, 2))
    )
  
  ti_model_summary <- ti_model_summary |>
    dplyr::filter(
      contrast == "Sigmoid vs Linear"
    )
  
  sigmoid_parameters <- ti_tidy |> 
    dplyr::left_join(ti_model_summary) |> 
    dplyr::relocate(
      path,
      nobs,
      reject_h0_1tail,
      # reject_h0_2tail,
      a:d,
      .before = 1
    )
  
  sub <- sigmoid_parameters |>
    dplyr::filter(path %in% ids)
  
  s1 <- sub |> 
    dplyr::mutate(
      path = factor(path, levels = ids),
      assay_group = dplyr::if_else(assay == "HAI", "HAI", "Non-HAI")
    ) |> 
    dplyr::arrange(path) |> 
    dplyr::mutate(
      model = dplyr::if_else(
        path %in% c(
          "fluvac-fl-hai-b-phuket-3073-2013-2015-16-hd-iiv",
          "uriv-hai-a-h1n1-michigan-45-2015-2017-18-sd-iiv",
          "fluvac-ga-hai-a-h1n1-michigan-45-2015-2017-18-sd-iiv", 
          "uriv-elisa-a-h3n2-switzerland-9715293-2013-2018-19-c-iiv",
          "uriv-elisa-a-h1n1-california-4-2009-2018-19-hd-iiv",
          "uriv-elisa-a-h1n1-california-4-2009-2017-18-hd-iiv"
        ),
        "Sigmoid", "Spline"
      )
    ) |> 
    dplyr::arrange(assay_group, model, path) |> 
    dplyr::group_by(assay_group, model) |> 
    dplyr::mutate(panel = LETTERS[dplyr::row_number()]) |> 
    dplyr::ungroup() |> 
    dplyr::arrange(assay_group, model, panel) |> 
    dplyr::select(
      study, assay, subtype, season, vaccine_type, model, panel, 
      # reject_h0_1tail,
      a:d
    ) #|> 
    # dplyr::rename("Non-linear favored" = reject_h0_1tail)
  
  sigmoid_table <- s1 |> 
    flextable::flextable() |>
    flextable::set_header_df(
      mapping = data.frame(
        col_keys = colnames(s1),
        line1 = c("", "", "", "", "", "", "", "Sigmoid parameter", "Sigmoid parameter", "Sigmoid parameter", "Sigmoid parameter"),
        line2 = colnames(s1),
        stringsAsFactors = FALSE
      ), key = "col_keys") |>
    flextable::set_header_labels(
      study = "Study",
      subtype = "Subtype/ lineage",
      assay = "Assay",
      model = "Model",
      vaccine_type = "Vaccine type",
      season = "Season",
      panel = "Panel"
    ) |>
    flextable::merge_h(part = "header") |>
    # flextable::width(width = 1.1, j = 1) |>
    # flextable::width(width = 1.1, j = 3) |>
    # flextable::width(width = 1.7, j = c(4)) |>
    flextable::width(width = 0.5, j = c(2, 5, 6:9)) |>
    flextable::theme_box() |>
    flextable::align(align = "center", part = "all")
  
  path <- here::here(out_dir, glue::glue("table-{model_prefix}-sigmoid-parameter-{reliability}"))
  
  readr::write_rds(sigmoid_table, paste0(path, ".rds"))
  
  # wide html/png
  tbl_html <- paste0(path, ".html")
  tbl_png  <- paste0(path, ".png")

  htmltools::save_html(flextable::htmltools_value(sigmoid_table), tbl_html)

  webshot2::webshot(tbl_html, tbl_png, vwidth = 800, vheight = 600, delay = 2, zoom = 3)

  unlink(tbl_html)
  
}