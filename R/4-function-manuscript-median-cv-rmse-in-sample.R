# targets::tar_load(strain_data)
# targets::tar_load(ti_reliability_1) #model_object
# targets::tar_load(ti_cv_rmse_model_summary_reliability_1) #cv_rmse_model_summary
# # ti_reliability_1, ti_cv_rmse_model_summary_reliability_1, strain_data
function_table_in_sample_metrics <- function(model_object, cv_rmse_model_summary, strain_data) {
  function_extract_gof <- function(model_object, results_dirs) {
    # extract the internal list of model fits
    model_list <- model_object$model
    
    # collapse the tidy outputs into a single tibble
    in_sample_gof <- purrr::map_df(
      .x = seq_along(model_list),
      .f = ~ model_list[[.x]]$in_sample_gof,
      .id = "i"
    ) |>
      dplyr::select(-i)
    
    return(in_sample_gof)
  }
  
  gof <- function_extract_gof(model_object)
  
  gof1 <- gof |> 
    # dplyr::select(
    #   assay, subtype, dplyr::contains("lm"), dplyr::contains("sigmoid") , dplyr::contains("spline")
    # ) |>
    tidyr::pivot_longer(c(dplyr::contains("lm"), dplyr::contains("sigmoid") , dplyr::contains("spline"))) |> 
    tidyr::separate(
      name, into = c("metric", "model"),
      sep = "_(?=[^_]+$)"
    ) |> 
    dplyr::select(
      -path,
      -subtype_season
    )
  
  gof2 <- gof1 |> 
    dplyr::group_by(
      assay, subtype, model, metric
    ) |> 
    dplyr::reframe(
      n = sum(!is.na(value)),
      median = paste0(
        round(stats::median(value, na.rm = TRUE), 2),
        " [",
        paste(round(stats::quantile(value, probs = c(0.25, 0.75), na.rm = TRUE), 2),
              collapse = ", "),
        "]"
      )
    ) |> 
    dplyr::bind_rows(
      gof1 |> 
        dplyr::group_by(
          assay, model, metric
        ) |> 
        dplyr::reframe(
          subtype = "Total",
          n = sum(!is.na(value)),
          median = paste0(
            round(stats::median(value, na.rm = TRUE), 2),
            " [",
            paste(round(stats::quantile(value, probs = c(0.25, 0.75), na.rm = TRUE), 2),
                  collapse = ", "),
            "]"
          )
        )
    ) |> 
    dplyr::mutate(
      model = dplyr::case_when(
        model == "lm" ~ "Linear",
        model == "sigmoid" ~ "Sigmoid",
        model == "spline" ~ "Natural cubic spline")
    )
  
  cv_rmse <- cv_rmse_model_summary |>
    dplyr::mutate(
      mean_cv_rmse  = as.numeric(stringr::str_match(paste_cv_rmse, "=\\s*([\\d.]+)")[, 2]),
      lower_cv_rmse = as.numeric(stringr::str_match(paste_cv_rmse, "\\[([\\d.]+)")[, 2]),
      upper_cv_rmse = as.numeric(stringr::str_match(paste_cv_rmse, ",\\s*([\\d.]+)")[, 2])
    ) |> 
    dplyr::left_join(strain_data)
  
  all_cv_rmse_in_sample <- gof1 |> 
    dplyr::mutate(
      model = dplyr::case_when(
        model == "lm" ~ "Linear",
        model == "sigmoid" ~ "Sigmoid",
        model == "spline" ~ "Natural cubic spline")
    ) |> 
    dplyr::full_join(cv_rmse |> dplyr::select(model:season,"cv_rmse" =  mean_cv_rmse)) |>
    tidyr::pivot_wider(names_from = metric, values_from = value) |> 
    tidyr::pivot_longer(c(opt_deg_free, cv_rmse, rmse, mae, rsq,rsq_adj)) |> 
    dplyr::filter(
      c(name == "opt_deg_free" & model == "spline") | name != "opt_deg_free"
    ) |> 
    tidyr::pivot_wider(
      # names_from = model, values_from = value
    )
  
  
  cv_rmse2 <- cv_rmse |> 
    dplyr::group_by(
      assay, subtype, model
    ) |> 
    dplyr::reframe(
      n = sum(!is.na(mean_cv_rmse)),
      cv_rmse = paste0(
        round(stats::median(mean_cv_rmse, na.rm = TRUE), 2),
        " [",
        paste(round(stats::quantile(mean_cv_rmse, probs = c(0.25, 0.75), na.rm = TRUE), 2),
              collapse = ", "),
        "]"
      )
    ) |> 
    dplyr::bind_rows(
      cv_rmse |> 
        dplyr::group_by(
          assay, model
        ) |> 
        dplyr::reframe(
          subtype = "Total",
          n = sum(!is.na(mean_cv_rmse)),
          cv_rmse = paste0(
            round(stats::median(mean_cv_rmse, na.rm = TRUE), 2),
            " [",
            paste(round(stats::quantile(mean_cv_rmse, probs = c(0.25, 0.75), na.rm = TRUE), 2),
                  collapse = ", "),
            "]"
          )
        )
    )
  
  cv_rmse_gof <- gof2 |> 
    dplyr::full_join(cv_rmse2) |> 
    tidyr::pivot_wider(names_from = metric, values_from = median) |> 
    dplyr::mutate(assay = factor(assay, levels = c("HAI", "MN", "ELISA")),
                  n = as.character(n)) |> 
    dplyr::relocate(rmse, .after = cv_rmse) |> 
    dplyr::arrange(assay, subtype) |> 
    dplyr::select(-mae)
  
  # cv_rmse_gof |> 
  #  dplyr::filter(assay == "HAI") |> 
  #   tidyr::pivot_longer(c(4:8)) |> 
  #   tidyr::pivot_wider(names_from = model, values_from = value) |> 
  #   dplyr::mutate(
  #     name = dplyr::case_when(
  #       name == "cv_rmse" ~ "CV RMSE",
  #       name == "rmse" ~ "RMSE",
  #       name == "rsq" ~ "R2",
  #       name == "rsq_adj" ~ "Adj. R2",
  #     )
  #   ) |> 
  #   dplyr::filter(name != "n")
  
  
  fuction_table_metrics <- function(cv_rmse_gof) {
    f <- cv_rmse_gof |> 
      flextable::flextable() |>
      # set two-line header
      flextable::set_header_df(
        mapping = data.frame(
          col_keys = colnames(cv_rmse_gof),
          line2 = c(rep("", 4), rep("Median [Q1, Q3]", 4)),
          line1 = c(rep("", 4), "Out-of-sample", rep("In-sample", 3)),
          line3 = colnames(cv_rmse_gof),
          stringsAsFactors = FALSE
        ),
        key = "col_keys"
      ) |>
      flextable::merge_h(part = "header") |>
      # nicer labels
      flextable::set_header_labels(
        subtype = "Subtype",
        assay = "Assay",
        model = "Model",
        cv_rmse = "CV RMSE",
        rmse = "RMSE",
        mae = "MAE",
        rsq = "R2",
        rsq_adj = "Adj. R2"
      ) |>
      flextable::align(align = "center", part = "header") |>
      flextable::theme_box() |>
      flextable::align(align = "center", part = "all") |>
      # bold entire last row where subtype == "Total"
      flextable::bold(i = ~ subtype == "Total", bold = TRUE, part = "body")
    
    return(f)
  }
  
  hai <- cv_rmse_gof |> 
    dplyr::filter(assay == "HAI") |> 
    fuction_table_metrics()
  
  mn <- cv_rmse_gof |> 
    dplyr::filter(assay == "MN") |> 
    fuction_table_metrics()
  
  elisa <- cv_rmse_gof |> 
    dplyr::filter(assay == "ELISA") |> 
    fuction_table_metrics()
  
  
  
  return(
    list(
     "all-cv-rmse-in-sample" = all_cv_rmse_in_sample,
      "median-cv-rmse-in-sample-hai" = hai,
      "median-cv-rmse-in-sample-mn" = mn,
      "median-cv-rmse-in-sample-elisa" = elisa
    )
  )
}

save_in_sample_table <- function(
    tables,
    model_prefix,
    out_dir = here::here("results/manuscript"),
    sensitivity = FALSE,
    reliability = NULL,
    prior_intercept
) {
  
  # Define suffix once
  suffix <- if (isTRUE(sensitivity)) "-sens" else ""
  
  # Ensure output directories exist
  fs::dir_create(out_dir)
  fs::dir_create(here::here("results/output"))
  
  # Define common filename components
  file_prefix <- glue::glue(
    "{model_prefix}-model-{prior_intercept}-{reliability}{suffix}"
  )
  
  # ---- Save flextables ----
  # These are the flextable objects returned by function_new_model_table()
  flextable_names <- c(
    "median-cv-rmse-in-sample-hai",
    "median-cv-rmse-in-sample-mn",
    "median-cv-rmse-in-sample-elisa"
  )
  
  table_paths <- purrr::map(
    flextable_names,
    function(table_name) {
      
      ft <- tables[[table_name]]
      
      path <- here::here(
        out_dir,
        glue::glue("table-{file_prefix}-{table_name}{suffix}")
      )
      
      # Save flextable object as RDS
      rds_path <- glue::glue(path, ".rds")
      
      readr::write_rds(ft, rds_path)
      
      # Define HTML and PNG paths
      tbl_html <- glue::glue(path, ".html")
      tbl_png  <- glue::glue(path, ".png")
      
      # Save temporary HTML
      htmltools::save_html(
        flextable::htmltools_value(ft),
        tbl_html
      )
      
      # Save PNG
      webshot2::webshot(
        tbl_html,
        tbl_png,
        vwidth = 700,
        vheight = 600,
        delay = 2,
        zoom = 3
      )
      
      # Remove temporary HTML
      unlink(tbl_html)
      
    }
  )
  
}
