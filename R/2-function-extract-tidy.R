# collect model parameter estimates from all models ----
function_extract_tidy <- function(model_object, results_dirs) {
  # extract the internal list of model fits
  model_list <- model_object$model

  # collapse the tidy outputs into a single tibble
  tidy_df <- purrr::map_df(
    .x = seq_along(model_list),
    .f = ~ model_list[[.x]]$mod_tidy,
    .id = "i"
  ) |>
    dplyr::mutate(
      # Add confidence intervals
      lower_ci = estimate - 1.96 * std.error,
      upper_ci = estimate + 1.96 * std.error,
      .after = estimate
    ) |>
    dplyr::select(-i)

  return(tidy_df)
}
