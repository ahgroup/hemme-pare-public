function_extract_posterior_delta <- function(model_object, posterior_delta, results_dirs) {
  # extract the internal list of model fits
  model_list <- model_object$model

  posterior_delta <-
    seq_along(model_list) |>
    purrr::map_df(
      function(i) {
        # rmse_obj <- model_list[[i]]$posterior_delta
        rmse_obj <- model_list[[i]][[posterior_delta]]

        # Safely handle NULL posterior objects
        if (is.null(rmse_obj)) {
          return(
            tibble::tibble(
              # i = i,
              path = character(),
              study = character(),
              assay = character(),
              subtype = character(),
              strain = character(),
              strain_short = character(),
              vaccine_type = character(),
              season = character(),
              subtype_season = character(),
              contrast = character(),
              value = numeric()
            )
          )
        }

        rmse_obj |>
          tidyr::unnest(cols = dplyr::everything())
      }
    ) |>
    dplyr::mutate(
      tidy_contrast = stringr::str_remove(contrast, "\\s*\\(\\d+\\)")
    ) |>
    dplyr::ungroup() |>
    dplyr::nest_by(
      path,
      study,
      assay,
      subtype,
      strain,
      vaccine_type,
      season,
      subtype_season
    ) |>
    dplyr::mutate(
      name = paste0(
        study,
        "-",
        assay,
        "-",
        strain,
        "-",
        season,
        "-",
        vaccine_type
      ) |>
        stringr::str_to_lower() |>
        stringr::str_replace_all("/", "-") |>
        stringr::str_replace_all(" ", "-") |>
        stringr::str_replace_all("à", "a"),
      .before = 1
    ) |>
    dplyr::ungroup() |>
    dplyr::rename(posterior_delta_data = data) |>
    dplyr::arrange(study, assay, subtype, strain, season, vaccine_type)

  return(posterior_delta)
}
