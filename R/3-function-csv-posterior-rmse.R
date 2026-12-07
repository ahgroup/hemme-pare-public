function_csv_posterior_rmse <- function(model_posterior_rmse_delta_summary, results_dirs) {

  # create the posterior RMSE table
  posterior_delta <- model_posterior_rmse_delta_summary |>
    dplyr::filter(
      stringr::str_detect(contrast, "vs Linear")
    ) |> 
    dplyr::mutate(
      contrast = stringr::str_remove(contrast, "\\s*\\(\\d+\\)")
    ) |> 
    dplyr::select(
      Study = study,
      Assay = assay,
      Season = season,
      Subtype = subtype,
      Strain = strain,
      "Vaccine type" = vaccine_type,
      N = nobs,
      "Linear (95% CrI)" = Linear,
      "Sigmoid (95% CrI)" = Sigmoid,
      "Natural cubic spline (95% CrI)" = Spline,
      "Optimal NCS DF" = best_deg_free,
      Probability = probability,
      contrast
    ) |> 
    dplyr::mutate(
      Subtype = factor(Subtype, levels = c("A/H1N1", "A/H3N2", "B/Victoria", "B/Yamagata")),
      year = stringr::str_extract(Strain, "\\d{4}$") |> as.integer(),
      Assay = factor(Assay, 
                     levels = c("HAI", "MN", "ELISA")
      )
    ) |> 
    tidyr::pivot_wider(
      names_from = contrast,
      values_from = Probability
    ) |> 
    dplyr::rename(
      "Probability: Sigmoid vs Linear" = `Sigmoid vs Linear`,
      "Probability: Spline vs Linear" = `Spline vs Linear`
    ) |>
    droplevels() |>
    dplyr::arrange(Assay, Study, Subtype, Strain, year) |>
    dplyr::select(-year) 
  
  return(posterior_delta)
}
