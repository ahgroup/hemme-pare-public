# collect posterior diff rmse from all models ----
function_posterior_rmse_delta_summary <- function(
    model_posterior_rmse_summary,
    model_posterior_delta_summary,
    results_dirs
) {
  
  table_posterior_delta <- model_posterior_rmse_summary |> 
    dplyr::mutate(dplyr::across(c(mean, lower, upper), ~ round(.x, 2)),
                  estimate = paste0(mean, " (", lower, ", ", upper, ")")) |>
    dplyr::select(-mean, -lower, -upper) |>
    tidyr::pivot_wider(names_from = model, values_from = estimate) |>
    dplyr::full_join(
      model_posterior_delta_summary,
    ) |>
    dplyr::mutate(
      dplyr::across(c(mean, lower, upper), ~ round(.x, 2)),
      diff_estimate = paste0(mean, " (", lower, ", ", upper, ")"),
      # reject_h0_2tail = dplyr::case_when(
      #   c(probability > 0.975 | probability < 0.025) ~ "*",
      #   TRUE ~ ""
      # ),
      # reject_h0_2tail = dplyr::case_when(
      #   probability > 0.975 ~ "Linear",
      #   probability < 0.025 ~ "Non-linear",
      #   TRUE ~ "No preference"
      # ),
      reject_h0_1tail = dplyr::case_when(
        probability < 0.05 ~ "*",
        TRUE ~ ""
      ),
      reject_h0_1tail_linear = dplyr::case_when(
        probability > 0.95 ~ "*",
        TRUE ~ ""
      )
    )
  
  return(table_posterior_delta)
}
