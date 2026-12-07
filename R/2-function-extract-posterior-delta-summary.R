# collect posterior diff rmse from linear and best spline models ----
function_extract_posterior_delta_summary <- function(
  model_object,
  posterior_delta_summary,
  results_dirs
) {
  # extract the internal list of model fits
  model_list <- model_object$model

  posterior_delta_summary <- purrr::map_df(
    seq_along(model_list),
    ~ model_list[[.x]][[posterior_delta_summary]],
    .id = "i"
  ) |>
    dplyr::mutate(
      dplyr::across(where(is.double), ~ round(.x, 4))
    ) |>
    dplyr::select(-i)

  return(posterior_delta_summary)
}
