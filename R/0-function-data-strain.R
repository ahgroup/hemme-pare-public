function_data_strain <- function(pare_data) {
  # extract distinct strains and related info
  strain_data <- pare_data |>
    dplyr::select(
      strain,
      # strain_short,
      type,
      subtype
    ) |>
    dplyr::distinct()

  return(strain_data)
}
