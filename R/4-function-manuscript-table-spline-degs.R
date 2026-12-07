function_table_opt_df <- function(model_summary, strain_data, reliability) {
  n_percent_opt_df <- model_summary |> 
    tidyr::drop_na(opt_deg_free) |> 
    dplyr::group_by(opt_deg_free, assay) |> 
    dplyr::count() |> 
    dplyr::group_by(assay) |> 
    dplyr::mutate(
      N = sum(n),
      percent = scales::label_percent(accuracy = 1)(n / N),
      n_percent = paste0(n, " (", percent, ")"),
      subtype = "Total"
    ) |> 
    dplyr::arrange(assay, opt_deg_free) |> 
    dplyr::select(-n:-percent) 
  
  n_percent_opt_df_subtype <- model_summary |> 
    dplyr::full_join(strain_data) |> 
    tidyr::drop_na(opt_deg_free) |> 
    dplyr::group_by(opt_deg_free, subtype, assay) |> 
    dplyr::count() |> 
    dplyr::group_by(subtype, assay) |> 
    dplyr::mutate(
      N = sum(n),
      percent = scales::label_percent(accuracy = 1)(n / N),
      n_percent = paste0(n, " (", percent, ")")
    ) |> 
    dplyr::arrange(assay, opt_deg_free) |> 
    dplyr::select(-n:-percent)
  
  n_percent_opt_df2 <- n_percent_opt_df_subtype |> 
    dplyr::full_join(n_percent_opt_df)
  
  opt_df <- n_percent_opt_df2 |> 
    tidyr::pivot_wider(
      names_from = opt_deg_free, 
      values_from = n_percent, 
      values_fill = "0"
    ) |> 
    dplyr::mutate(
      assay = factor(assay, levels = c("HAI", "MN", "ELISA")),
      subtype = factor(
        subtype, 
        levels = c("A/H1N1", "A/H3N2", "B/Victoria", "B/Yamagata", "Total")
      )
    ) |> 
    dplyr::arrange(assay, subtype) 
  
  opt_df_table <- opt_df |> 
    flextable::flextable() |>
    # set two-line header
    flextable::set_header_df(
      mapping = data.frame(
        col_keys = colnames(opt_df),
        line1 = dplyr::case_when(
          stringr::str_detect(colnames(opt_df), "^[0-9]") ~ 
            "Optimal degree of freedom",
          
          TRUE ~ ""
        ),
        line2 = colnames(opt_df),
        stringsAsFactors = FALSE
      ),
      key = "col_keys"
    ) |>
    flextable::set_header_labels(
      subtype = "Subtype",
      assay = "Assay"
    ) |>
    flextable::merge_h(part = "header") |>
    flextable::align(align = "center", part = "header") |>
    flextable::theme_box() |>
    flextable::align(align = "center", part = "all") |>
    # bold entire last row where subtype == "Total"
    flextable::bold(i = ~ subtype == "Total", bold = TRUE, part = "body")
  
  readr::write_rds(
    opt_df,
    here::here("results/output", glue::glue("{model_prefix}-opt-df-{reliability}.rds"))
  )
  
  # write rds
  readr::write_rds(
    opt_df_table,
    here::here(
      "results/manuscript",
      glue::glue("table-{model_prefix}-spline-opt-df-{reliability}.rds")
    )
  )
  
  return(
    list(
      opt_df = opt_df,
      opt_df_table = opt_df_table
    )
  )
}
