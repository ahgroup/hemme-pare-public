function_csv_cv_rmse_summary <- function(model_cv_rmses, results_dirs){
  
  cv_n <- model_cv_rmses |>
    dplyr::select(
      Study = study,
      Assay = assay,
      Season = season,
      Subtype = subtype,
      Strain = strain,
      "Vaccine type" = vaccine_type,
      n,
      wflow_id,
      "Optimal NCS DF" = opt_deg_free
    )
  
  cv_rmse_tbl <- model_cv_rmses |>
    dplyr::mutate(
      mean = round(mean, 2),
      std_err = round(std_err, 2),
      estimate = paste0(mean, " (", std_err, ")")
    ) |>
    dplyr::select(
      Study = study,
      Assay = assay,
      Season = season,
      Subtype = subtype,
      Strain = strain,
      "Vaccine type" = vaccine_type,
      estimate,
      n,
      wflow_id,
      opt_deg_free
    ) |>
    tidyr::pivot_wider(names_from = wflow_id, values_from = c(estimate, n)) |>
    dplyr::relocate(estimate_Sigmoid, .after = estimate_Linear) |>
    dplyr::relocate(n_Sigmoid, .after = n_Linear) |>
    dplyr::relocate(opt_deg_free, .after = estimate_Sigmoid) |>
    dplyr::mutate(
      Subtype = factor(
        Subtype,
        levels = c("A/H1N1", "A/H3N2", "B/Victoria", "B/Yamagata")
      ),
      year = stringr::str_extract(Strain, "\\d{4}$") |> as.integer(),
      Assay = factor(Assay, levels = c("HAI", "MN", "ELISA")
      )
    ) |>
    droplevels() |>
    dplyr::arrange(Assay, Study, Subtype, Strain, year) |>
    dplyr::select(-year) |> 
    dplyr::rowwise() |> 
    dplyr::mutate(
      n_opt_deg_free_NCS = dplyr::cur_data()[[paste0("n_NCS (", opt_deg_free, ")")]],
      .after = n_Sigmoid
    ) |>
    dplyr::rename(
      "Optimal NCS DF" = opt_deg_free
    )
  
  return(cv_rmse_tbl)
}
