function_table_study_summary <- function(pare_data_nested_reliability, results_dirs, out_dir) {
  
  pare_data <- pare_data_nested_reliability |> 
    dplyr::filter(reliability == 1) |> 
    dplyr::select(data) |> 
    tidyr::unnest(data) |> 
    dplyr::arrange(season, assay) |>
    tidyr::drop_na(titer_increase_log2)
  
  # number of unique subject ids for a study
  unique_subjects <- pare_data |>
    dplyr::group_by(study) |>
    dplyr::distinct(track_id) |>
    dplyr::count() |>
    dplyr::mutate(
      n = prettyNum(n, big.mark = ",", scientific = FALSE)
    )
  
  # number of homologous pairs
  assay_pairs_dat <- pare_data |>
    dplyr::group_by(study, season, assay, subtype, strain) |>
    dplyr::distinct(season_subject_id) |>
    dplyr::count() |> 
    dplyr::group_by(study, assay) |>
    dplyr::reframe(
      homologous_pairs = prettyNum(sum(n), big.mark = ",", scientific = FALSE)
    ) |> 
    dplyr::mutate(
      assay_pairs = paste0(assay, ": ", homologous_pairs)
    ) |> 
    dplyr::group_by(study) |>
    dplyr::reframe(
      assay_pairs = stringr::str_c(unique(na.omit(assay_pairs)), collapse = ", \n"), # add "ENTER" after comma
    )
  
  n_analysis <- pare_data |>
    dplyr::group_by(study, season, assay, strain, vaccine_type) |>
    dplyr::reframe(n = 1) |>
    dplyr::group_by(study, assay) |> 
    dplyr::reframe(N = sum(n))  |> 
    dplyr::group_by(study, assay) |>
    dplyr::mutate(
      n_analysis = paste0(assay, ": ", N)
    ) |> 
    dplyr::group_by(study) |>
    dplyr::reframe(
      n_analysis = stringr::str_c(unique(na.omit(n_analysis)), collapse = ", \n"), # add "ENTER" after comma
    )
  
  # summarize vaccine info
  vac_dat <- pare_data |> 
    dplyr::mutate(
      vaccine_type = factor(
        vaccine_type, 
        levels = unique(c("SD-IIV", "SD-IIV ID", "HD-IIV", "a-IIV", "LAIV", "c-IIV", "RIV")))#,
      # vaccine_route = factor(
      #   dplyr::case_when(
      #     vaccine_route == "Intramuscular" ~ "IM",
      #     vaccine_route == "Intradermal" ~ "ID",
      #     vaccine_route == "Intranasal" ~ "IN"
      #   ),
      #   levels = c("IM", "ID", "IN")
      # )
    ) |> 
    dplyr::group_by(study, vaccine, vaccine_type) |>
    dplyr::reframe(
      vaccine_routes =  stringr::str_c(unique(na.omit(vaccine_route)), collapse = ", "),
    ) |>
    dplyr::arrange(vaccine_type) |> 
    dplyr::mutate(
      vaccine_vaccine_route = paste0(vaccine, " (", vaccine_routes, ")" ),
      vaccine_type_vaccine_route = paste0(vaccine_type, " (", vaccine_routes, ")" )
    ) |>
    dplyr::group_by(study) |> 
    dplyr::reframe(
      vaccines = stringr::str_c(unique(na.omit(vaccine_vaccine_route)), collapse = "; "),
      vaccine_types = stringr::str_c(unique(na.omit(vaccine_type_vaccine_route)), collapse = "; ")
    ) |> 
    dplyr::mutate(
      vaccine_formulation_type = dplyr::case_when(
        study == "SysFlu" ~ "Seasonal, Pandemic A/H1N1",
        TRUE ~ "Seasonal"
      ),
      vaccines = stringr::str_remove_all(vaccines, " \\(IM\\)"),
      vaccine_types = stringr::str_remove_all(vaccine_types, " \\(IM\\)"),
      .before = vaccines
    )
  
  # lists seasons, assay, and strains by subtype/lineage
  strain_season_dat <- pare_data |> 
    dplyr::group_by(study) |> 
    dplyr::reframe(
      seasons = stringr::str_c(unique(na.omit(season)), collapse = ", "),
      seasons = dplyr::if_else(
        stringr::str_detect(seasons, ","),
        paste0(
          stringr::str_extract(seasons, "^\\d{4}-\\d{2}"),
          " to ",
          stringr::str_extract(seasons, "\\d{4}-\\d{2}$")
        ),
        seasons
      ),
      assays = stringr::str_c(unique(na.omit(assay)), collapse = ", "),
      h1_strains = stringr::str_c(unique(na.omit(strain[subtype == "A/H1N1"])), collapse = ", "),
      h3_strains = stringr::str_c(unique(na.omit(strain[subtype == "A/H3N2"])), collapse = ", "),
      b_vic_strains = stringr::str_c(unique(na.omit(strain[subtype == "B/Victoria"])), collapse = ", "),
      b_yam_strains = stringr::str_c(unique(na.omit(strain[subtype == "B/Yamagata"])), collapse = ", ")
    ) |> 
    dplyr::mutate(
      dplyr::across(c(h1_strains:b_yam_strains), ~ stringr::str_remove_all(., "H1N1/|H3N2/")),
      dplyr::across(dplyr::everything(), ~ stringr::str_replace_all(., "^$", "-"))
    ) 
  
  tbl_dat <- list(n_analysis,vac_dat, strain_season_dat, assay_pairs_dat, unique_subjects) |> 
    purrr::reduce(dplyr::full_join) |> 
    dplyr::mutate(
      study = factor(study, levels = c("HK pediatric trial", "PIVOT", "Hà Nam", "Mayo", "FluVac-FL", "FluVac-PA", "FluVac-GA", "FluVac-CCF", "URIV", "SysFlu")
    )) |> 
    dplyr::arrange(study)
  
  # create the covariate table using flextable for LaTeX output
  table_study_summary <- tbl_dat |> 
    dplyr::select(
      study,
      seasons,
      vaccine_formulation_type,
      vaccine_types,
      n,
      assay_pairs,
      n_analysis
    ) |> 
    dplyr::relocate(seasons, .before = vaccine_formulation_type) |> 
    dplyr::mutate(
      vaccine_types = stringr::str_replace_all(
        vaccine_types,  "IIV \\(IM\\); IIV \\(ID\\)", 
        "IIV (IM, ID)"),
      vaccine_types = stringr::str_remove_all(vaccine_types, " \\(IM\\)"),
      vaccine_types = stringr::str_replace(vaccine_types, "SD-IIV; SD-IIV ID \\(ID\\)", "SD-IIV (IM, ID)")
    ) |> 
    flextable::flextable() |> 
    # set column labels
    flextable::set_header_labels(
      study = "Study",
      seasons = "Seasons",
      vaccine_formulation_type = "Vaccine coverage",
      vaccine_types = "Vaccine types†",
      n = "Unique subjects",
      assay_pairs = "Assays: sample pairs",
      n_analysis = "Analysis subsets‡"
    ) |> 
    # apply bold styling to column labels
    flextable::bold(part = "header") |>
    flextable::theme_vanilla() |> 
    # center-align all columns
    flextable::align(align = "center", part = "all") |>
    
    # add footnote
    # flextable::add_footer_lines("† Vaccines were administered by intramuscular (IM) injection unless noted otherwise. IN - Intranasal; ID - Intradermal. ‡ Analysis subsets are stratified by study x season x vaccine type  x assay x strain") |>
    
    # set column widths
    flextable::width(
      j = "seasons",
      width = 1.4
    )  |>
    
    # set column widths
    flextable::width(
      j = "study",
      width = 1
    )  |>
    # set column widths
    flextable::width(
      j = "vaccine_types",
      width = 1.23
    ) |>
    # set column widths
    flextable::width(
      j = "assay_pairs",
      width = 1.2
    )
  
  # table_study_summary
  
  path <- here::here(out_dir, "table-study-overview")
  
  # save rds
  readr::write_rds(table_study_summary, glue::glue(path, ".rds"))
  
  # wide html/png
  tbl_html <- glue::glue(path, ".html")
  tbl_png  <- glue::glue(path, ".png")

  # save flextable as an HTML file
  htmltools::save_html(
    flextable::htmltools_value(table_study_summary),
    tbl_html
  )

  # capture the HTML as an image (e.g., PNG format)
  webshot2::webshot(
    tbl_html,
    tbl_png,
    vwidth = 800,
    vheight = 800,
    delay = 2,
    zoom = 3
  )

  # cleanup
  unlink(tbl_html)
  
  return(table_study_summary)
}