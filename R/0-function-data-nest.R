function_data_nest <- function(pare_data, reliability_values) {
  
  reliability_i <- reliability_values |> 
    as.numeric() |>
    (\(x) x[!is.na(x)])()
  
  data_nested <- pare_data |> 
    # clean study name
    dplyr::mutate(
      study = dplyr::if_else(
        stringr::str_detect(study, " \\("),
        stringr::str_replace(study, " \\(", "-") |> 
          stringr::str_remove("\\)"),
        study
      ),
      study_id = study
    ) |> 
    # nest data
    dplyr::nest_by(
      study,
      assay,
      type,
      subtype,
      strain,
      season,
      vaccine_type
    ) |>
    dplyr::ungroup() |>
    # add name for subset, and add subset metadata back into "data" column
    dplyr::mutate(
      name = paste0(study, "-", assay, "-", strain, "-", season, "-", vaccine_type) |>
        stringr::str_to_lower() |>
        stringr::str_replace_all(" ", "-") |>
        stringr::str_replace_all("/", "-") |>
        stringr::str_remove_all("\\(") |>
        stringr::str_remove_all("\\)") |>
        stringr::str_replace_all("à", "a"),
      pass_n_check = purrr::map_int(data, \(x) {
        sum(x$pretiter_log2 > min(x$pretiter_log2, na.rm = TRUE), na.rm = TRUE)
      }) >= 7, # does subset have at least 6 observations larger than minimal values observed in data
      n_obs = purrr::map_int(data, nrow), 
      .before = 1
    ) |>
    dplyr::arrange(
      study, assay, type, subtype, strain, season, vaccine_type
    ) |>
    dplyr::filter(
      n_obs > 7,
      # pass_n_check == T
      ) |>
    dplyr::mutate(
      index = dplyr::row_number(),
      split_group = dplyr::ntile(dplyr::row_number(), 14L),
      .after = 1
    ) |> 
    droplevels() |>
    dplyr::mutate(
      mean_pretiter_log2 = purrr::map_dbl(
        data,
        ~ mean(.x$pretiter_log2, na.rm = TRUE)
      ), # observed mean
      variance_pretiter_log2 = purrr::map_dbl(
        data,
        ~ stats::var(.x$pretiter_log2, na.rm = TRUE)
      ), # observed sample variance
      data = purrr::map2(data, mean_pretiter_log2, \(data, mean_pre) {
        
        tidyr::expand_grid(
          data,
          reliability = reliability_i
        ) |>
          # dplyr::arrange(reliability, .row_id) |>
          dplyr::mutate(
            pretiter_log2 = mean_pre + reliability * (pretiter_log2 - mean_pre),
            titer_increase_log2 = posttiter_log2 - pretiter_log2
          )
      })
    ) |> 
    dplyr::select(
      name, index, pass_n_check, n_obs,
      study, assay, type, subtype, strain, season, vaccine_type,
      data, split_group,
      mean_pretiter_log2,
      variance_pretiter_log2
    ) |> 
    tidyr::unnest(data) |>
    dplyr::group_by(
      name,
      index,
      pass_n_check,
      n_obs,
      split_group,
      study,
      assay,
      type,
      subtype,
      strain,
      season,
      vaccine_type,
      reliability,
      mean_pretiter_log2,
      variance_pretiter_log2
    ) |>
    tidyr::nest() |>
    dplyr::ungroup() |> 
    dplyr::mutate(
      data = purrr::map2(data, study, ~ dplyr::mutate(.x, study = .y, .before = 2)),
      data = purrr::map2(data, season, ~ dplyr::mutate(.x, season = .y, .before = 3)), 
      data = purrr::map2(data, assay, ~ dplyr::mutate(.x, assay = .y, .before = 4)),
      data = purrr::map2(data, type, ~ dplyr::mutate(.x, type = .y, .before = 5)), 
      data = purrr::map2(data, subtype, ~ dplyr::mutate(.x, subtype = .y, .before = 6)), 
      data = purrr::map2(data, strain, ~ dplyr::mutate(.x, strain = .y, .before = 7)), 
      data = purrr::map2(data, vaccine_type, ~ dplyr::mutate(.x, vaccine_type = .y, .before = 8)),
      # reliability = as.character(reliability),
      reliability = as.numeric(reliability),
      error_variance = (1 - reliability) * variance_pretiter_log2, # implied measurement-error variance at a specified reliability
      error_sd = sqrt(error_variance),
      prop_variance_attributable = error_variance / variance_pretiter_log2, # proportion of observed variance attributable to the assumed error variance
      implied_reliability_error_variance_0.25 = 1 - (0.25 / variance_pretiter_log2),
      implied_reliability_error_variance_0.5 = 1 - (0.5 / variance_pretiter_log2),
    ) |> 
    dplyr::arrange(
      study, assay, subtype, strain, season, vaccine_type, reliability
    )
  
  return(data_nested)
  
}