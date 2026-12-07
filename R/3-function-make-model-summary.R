# model summary ----
function_make_model_summary <- function(
  model_posterior_delta_summary,
  results_dirs
) {
  model_summary <- model_posterior_delta_summary |>
    dplyr::filter(stringr::str_detect(contrast, "vs Linear")) |>
    dplyr::mutate(
      # reject_h0_2tail = dplyr::case_when(
      #   probability > 0.95 ~ "Linear",
      #   probability < 0.05 ~ "Non-linear",
      #   TRUE ~ "No preference"
      # ),
      reject_h0_1tail = dplyr::case_when(
        probability < 0.05 ~ "*",
        TRUE ~ ""
      ),
      reject_h0_1tail_linear = dplyr::case_when(
        probability > 0.95 ~ "*",
        TRUE ~ ""
      ),
      opt_deg_free = stringr::str_extract(contrast, "\\d+")
    ) |>
    dplyr::select(
      contrast,
      study,
      assay,
      strain,
      vaccine_type,
      season,
      opt_deg_free,
      mean,
      median,
      probability,
      # reject_h0_2tail,
      reject_h0_1tail,
      reject_h0_1tail_linear,
      nobs
    ) #|> 
    # dplyr::mutate(
    #   new = dplyr::case_when(
    #     reject_h0_2tail %in% c("Linear", "Non-linear") ~ reject_h0_2tail,
    #     reject_h0_2tail == "No preference" & mean < 0 ~ "Broad - Non-linear",
    #     reject_h0_2tail == "No preference" & mean >= 0 ~ "Broad - Linear"
    #     
    #   )
    # 
    # )

  return(model_summary)
}
