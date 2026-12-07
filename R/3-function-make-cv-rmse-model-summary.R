function_make_cv_rmse_model_summary <- function(model_cv_rmses, results_dirs) {
  cv_rmse_model_summary <- model_cv_rmses |>
    dplyr::filter(
      opt_df == "Yes" | model %in% c("Linear", "Sigmoid")
    ) |>
    dplyr::select(
      model,
      study,
      assay,
      strain,
      vaccine_type,
      season,
      opt_deg_free,
      paste_cv_rmse
    ) |> 
    dplyr::mutate(dplyr::across(dplyr::where(is.character), as.factor)) 

  return(cv_rmse_model_summary)
}
