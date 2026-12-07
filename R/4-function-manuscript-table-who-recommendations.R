function_table_who_recommendation <- function(pare_data, who_vaccine_reccs, results_dirs, out_dir) {
  
  study_seasons <- pare_data |>
    dplyr::distinct(season) |>
    tidyr::drop_na(season)
  
  vac_rec_tbl <- who_vaccine_reccs |>
    dplyr::select(1:6) |>
    tidyr::pivot_longer(
      c(3:6),
      names_to = "subtype",
      values_to = "strain"
    ) |>
    dplyr::mutate(
      strain = stringr::str_trim(strain),
      strain = dplyr::if_else(vaccine_type == "(egg)", strain, paste(strain, vaccine_type))
    ) |>
    dplyr::group_by(Season) |>
    dplyr::reframe(
      `A/H1N1` = stringr::str_c(unique(na.omit(strain[subtype == "A/H1N1"])), collapse = ", "),
      `A/H3N2` = stringr::str_c(unique(na.omit(strain[subtype == "A/H3N2"])), collapse = ", "),
      `B/Victoria` = stringr::str_c(unique(na.omit(strain[subtype == "B/Victoria"])), collapse = ", "),
      `B/Yamagata` = stringr::str_c(unique(na.omit(strain[subtype == "B/Yamagata"])), collapse = ", "),
    ) |>
    dplyr::mutate(
      `A/H3N2` = dplyr::if_else(
        stringr::str_detect(`A/H3N2`, "A/Cambodia/e0826360/2020"), "A/Cambodia/e0826360/2020", `A/H3N2`),
      `B/Yamagata` = dplyr::if_else(stringr::str_detect(`B/Yamagata`, "B/Phuket"), "B/Phuket/3073/2013",`B/Yamagata`),
      `B/Victoria` = dplyr::case_when(
        stringr::str_detect(`B/Victoria`, "B/Washington/2/2019") ~ "B/Washington/2/2019",
        stringr::str_detect(`B/Victoria`, "B/Austria/1359417/2021") ~ "B/Austria/1359417/2021",
        TRUE ~ `B/Victoria`),
    ) |>
    # keep only info from seasons included in the study
    dplyr::right_join(study_seasons, by = dplyr::join_by(Season == season)) |>
    flextable::flextable() |>
    flextable::theme_vanilla() |>
    # apply bold styling to column labels
    flextable::bold(part = "header") |>
    # center-align all columns
    flextable::align(align = "center", part = "all") |>
    # set column widths
    flextable::width(
      j = "Season",
      width = 1.5
    )
  
  # vac_rec_tbl
  
  path <- here::here(out_dir, "table-who-vaccine-recommendation")
  
  # save rds
  readr::write_rds(vac_rec_tbl, glue::glue(path, ".rds"))
  
  # wide html/png
  tbl_html <- glue::glue(path, ".html")
  tbl_png  <- glue::glue(path, ".png")

  # save html
  htmltools::save_html(flextable::htmltools_value(vac_rec_tbl), tbl_html)

  # capture the HTML as an png
  webshot2::webshot(
    tbl_html,
    tbl_png,
    vwidth = 1000,
    vheight = 800,
    delay = 2,
    zoom = 3
  )

  # remove html
  unlink(tbl_html)
  
  return(vac_rec_tbl)
}