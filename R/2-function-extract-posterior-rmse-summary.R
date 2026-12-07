# collect posterior rmse summary from linear and best spline models ----
function_extract_posterior_rmse_summary <- function(
  model_object,
  rmse_posterior_summary,
  results_dirs
) {
  # extract the internal list of model fits
  model_list <- model_object$model

  # extract the rmse_posterior_summary and round to two demical places
  posterior_rmse_summary <- purrr::map_df(
    seq_along(model_list),
    ~ model_list[[.x]][[rmse_posterior_summary]],
    .id = "i"
  ) |>
    dplyr::mutate(dplyr::across(where(is.double), ~ round(.x, 4)))

  return(posterior_rmse_summary)
}
