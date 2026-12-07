# collect cv rmes from all models ----
function_extract_cv_rmse <- function(model_object, results_dirs) {
  # extract the internal list of model fits
  model_list <- model_object$model

  cv_rmse <- purrr::map_df(
    seq_along(model_list),
    ~ model_list[[.x]]$rmse_cv,
    .id = "i"
  ) |>
    dplyr::mutate(
      deg_free = dplyr::if_else(
        stringr::str_detect(wflow_id, "spline_lm"),
        as.numeric(stringr::str_extract(wflow_id, "\\d+")),
        NA
      ),
      paste_cv_rmse = paste0(
        "CV RMSE = ",
        round(mean, 2),
        " [",
        round(mean - 1.96 * std_err, 2),
        ", ",
        round(mean + 1.96 * std_err, 2),
        "]"
      )
    ) |>
    dplyr::mutate(
      # extract deg_free from wflow_id;
      ncs_deg_free = as.numeric(stringr::str_extract(wflow_id, "\\d+")),

      # make labels for wflow_id
      wflow_id = factor(
        dplyr::case_when(
          wflow_id == "lm_lm" ~ "Linear",
          wflow_id == "sigmoid_nls" ~ "Sigmoid",
          stringr::str_detect(wflow_id, "spline") ~ paste0(
            "NCS (",
            ncs_deg_free,
            ")"
          )
        ),
        levels = c("Linear", "Sigmoid", paste0("NCS (", 1:6, ")")),
        labels = c("Linear", "Sigmoid", paste0("NCS (", 1:6, ")"))
      ),

      # make labels for model
      model = factor(
        dplyr::case_when(
          wflow_id == "Linear" ~ "Linear",
          wflow_id == "Sigmoid" ~ "Sigmoid",
          stringr::str_detect(wflow_id, "NCS") ~ "Natural cubic spline"
        ),
        levels = c("Linear", "Sigmoid", "Natural cubic spline")
      ),

      # categorical variable for optimal degree of freedom
      opt_df = dplyr::if_else(
        ncs_deg_free != opt_deg_free | is.na(ncs_deg_free),
        "No",
        "Yes"
      )
    ) |>
    dplyr::select(-wflow_id2, -.config, -.metric, -ncs_deg_free)

  return(cv_rmse)
}
