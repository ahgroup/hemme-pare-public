function_csv_gmt <- function(pare_data, results_dirs){
  
  # calculate the GMT for pre-titer, post-titer, and titer increase
  compute_gmt <- function(values) {
    2 ^ mean(log2(values), na.rm = T)
  }
  
  # compute and organize results
  gmt_res <- pare_data |> 
    dplyr::arrange(study) |> 
    dplyr::group_by(study, subtype, strain, assay, season, vaccine_type) |> 
    dplyr::reframe(
      pretiter_gmt = round(compute_gmt(pretiter), 2),
      posttiter_gmt = round(compute_gmt(posttiter), 2),
      titer_increase_gmt = round(compute_gmt(titer_increase), 2),
      n = dplyr::n()
    ) |> 
    dplyr::select(
      Study = study,
      Assay = assay,
      Season = season,
      Subtype = subtype,
      Strain = strain,
      "Vaccine type" = vaccine_type,
      "Pre-titer" = pretiter_gmt,
      "Post-titer" = posttiter_gmt,
      "Titer Increase" = titer_increase_gmt,
      n
    ) |> 
    dplyr::mutate(
      Subtype = factor(Subtype, levels = c("A/H1N1", "A/H3N2", "B/Victoria", "B/Yamagata")),
      year = stringr::str_extract(Strain, "\\d{4}$") |> as.integer(),
      Assay = factor(Assay, 
                     levels = c("HAI", "MN", "VNA", "ELISA", "IgG ELISpot")
      )
    ) |>
    droplevels() |>
    dplyr::arrange(Assay, Study, Subtype, Strain, year) |>
    dplyr::select(-year)
  
  return(gmt_res)
  
}