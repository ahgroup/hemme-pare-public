function_manuscript_plot_key <- function(ti, plot_order){
  
  main_rows <- tibble::tibble(
    name = plot_order,
    assay_group = c("hai", "hai", "non-hai", "non-hai"),
    model = c("sigmoid", "spline", "sigmoid", "spline"),
    text = "main"
  ) |> 
    tidyr::unnest(name)
  
  supp_rows <- main_rows |> 
    dplyr::mutate(
      model = dplyr::case_when(
        model == "sigmoid" ~ "spline",
        model == "spline" ~ "sigmoid",
        TRUE ~ model
      ),
      text = "supp"
    )
  
  plot_key <- dplyr::bind_rows(main_rows, supp_rows) 
  
  index_names <- ti |>  
    dplyr::select(
      name, index
    ) 
  
  plot_key2 <- dplyr::left_join(plot_key, index_names)
  
  plot_key3 <- plot_key2 |> 
    dplyr::group_by(assay_group, model, text) |> 
    tidyr::nest()
  
  return(plot_key3)
}

