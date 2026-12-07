function_plot_titer_scales <- function(pare_data) {
  
  titer_scales <- pare_data |>
  tidyr::drop_na(titer_increase_log2) |>
  dplyr::group_by(assay) |>
  dplyr::reframe(
    x_min = min(pretiter_log2),
    x_max = max(pretiter_log2),
    ti_min = min(titer_increase_log2),
    ti_max = max(titer_increase_log2)
  )
  
  return(titer_scales)
  
}

function_plot_titer_scales_reliability <- function(pare_data_nested_reliability) {
  
  titer_scales <- pare_data_nested_reliability |>
    dplyr::select(reliability, data) |> 
    tidyr::unnest(data) |> 
    tidyr::drop_na(titer_increase_log2) |>
    dplyr::group_by(assay, reliability) |>
    dplyr::reframe(
      x_min = min(pretiter_log2),
      x_max = max(pretiter_log2),
      ti_min = min(titer_increase_log2),
      ti_max = max(titer_increase_log2)
    )
  
  return(titer_scales)
  
}