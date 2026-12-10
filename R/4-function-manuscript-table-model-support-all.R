function_table_model_support_all <- function(
    ti_posterior_delta_summary_1,
    ti_posterior_delta_summary_0.9,
    ti_posterior_delta_summary_0.8,
    strain_data, 
    prior_intercept,
    sens = F
){
  
  ti_posterior_delta_summary_1 <- ti_posterior_delta_summary_1 |>
    dplyr::mutate(reliability = "Main")
  
  if (sens == F) {
    ti_posterior_delta_summary_0.9 <- ti_posterior_delta_summary_0.9 |>
      dplyr::mutate(reliability = "0.9")
    
    ti_posterior_delta_summary_0.8 <- ti_posterior_delta_summary_0.8 |>
      dplyr::mutate(reliability = "0.8")
    
    model_summary <- list(
      ti_posterior_delta_summary_1, #ti_posterior_delta_summary_cauchy_1
      ti_posterior_delta_summary_0.9,
      ti_posterior_delta_summary_0.8
    ) |> 
      purrr::reduce(dplyr::full_join)
    
  } else if (sens == T){
    model_summary <- ti_posterior_delta_summary_1
  }
  
  model_summary <- model_summary |>
    dplyr::filter(stringr::str_detect(contrast, "vs Linear")) |>
    dplyr::mutate(
      reject_h0_1tail = dplyr::case_when(
        probability > 0.95 ~ "Linear",
        probability < 0.05 ~ "Nonlinear",
        TRUE ~ "No preference"
      ),
      opt_deg_free = stringr::str_extract(contrast, "\\d+")
    ) |>
    dplyr::select(
      contrast,
      reliability,
      study,
      assay,
      strain,
      vaccine_type,
      season,
      opt_deg_free,
      mean,
      median,
      probability,
      reject_h0_1tail,
      nobs
    ) |> 
    dplyr::mutate(
      criterion = dplyr::case_when(
        reject_h0_1tail == "Linear" ~ "Strict - Linear",
        reject_h0_1tail == "Nonlinear" ~ "Strict - Nonlinear",
        reject_h0_1tail == "No preference" & mean < 0 ~ "Broad - Nonlinear",
        reject_h0_1tail == "No preference" & mean >= 0 ~ "Broad - Linear"
      ),
      contrast = stringr::str_remove(contrast, "\\s*\\(\\d+\\)") |> 
        stringr::str_remove(" vs Linear"),
      assay = factor(assay, levels = c("HAI","ELISA", "MN")),
      Broad =  dplyr::case_when(
        mean < 0 ~ "Yes",
        mean >= 0 ~ "No"
      ),
      Strict = dplyr::case_when(
        criterion != "Strict - Nonlinear" ~ "No",
        criterion == "Strict - Nonlinear" ~ "Yes",
      )
    )
  
  plot_data <- model_summary |> 
    dplyr::filter(reliability == "Main") |> 
    dplyr::select(
      contrast,
      assay,
      nobs,
      Broad,
      Strict
    ) |>
    tidyr::pivot_longer(
      c(Broad, Strict), 
      names_to = "Criterion", 
      values_to = "nonlinear_favored"
    )
  
  plot1 <- plot_data |> 
    ggplot2::ggplot(
      ggplot2::aes(
        y = nobs,
        x = Criterion,
        color = nonlinear_favored,
        fill = nonlinear_favored
      )
    ) +
    ggplot2::geom_point(
      position = ggplot2::position_jitterdodge(
        jitter.width = 0.65,
        dodge.width = 0.75
      ),
      size = 3,
      alpha = 0.25
    )  +
    # Mean for each group within each facet
    ggplot2::stat_summary(
      fun = mean,
      geom = "point",
      position = ggplot2::position_dodge(width = 0.75),
      size = 4,
      # shape = 23,
      ggplot2::aes(shape = "Mean sample size"),
      alpha = 1,
      stroke = 1,
      color = "white"
    ) +
    
    ggplot2::facet_grid(assay ~ contrast, scales = "free") +
    
    ggplot2::scale_color_manual(
      values = c("#D55E00", "#006CD1")
    ) +
    
    ggplot2::scale_fill_manual(
      values = c("#D55E00", "#006CD1")
    ) +
    ggplot2::scale_shape_manual(
      values = c(
        "Mean sample size" = 23#, # Mean
        # "Median" = 25
      )
    ) +
    theme_ms() +
    ggplot2::labs(
      x = "Criterion",
      color = "Nonlinear model favored",
      fill = "Nonlinear model favored",
      y = "Sample size (n)",
      shape = ""
    ) +
    ggplot2::guides(
      color = ggplot2::guide_legend(
        order = 1,
        override.aes = list(color = c("#D55E00", "#006CD1"))
      ),
      fill = ggplot2::guide_legend(order = 1),
      shape = ggplot2::guide_legend(
        order = 2,
        override.aes = list(color = "black")
      )
    )
  
  # plot1
  
  step0 <- model_summary |>
    dplyr::full_join(strain_data) |>
    dplyr::group_by(contrast, reliability, subtype, assay, criterion) |> 
    dplyr::count() |> 
    dplyr::ungroup() |> 
    tidyr::complete(
      tidyr::nesting(reliability, subtype, assay),
      contrast,
      criterion,
      fill = list(n = 0)
    ) |> 
    dplyr::group_by(contrast, reliability, subtype, assay) |> 
    dplyr::mutate(
      total = sum(n)
    ) |> 
    dplyr::ungroup() |> 
    dplyr::filter(criterion != "Broad - Linear") |> 
    tidyr::drop_na(contrast)
  
  step1 <- step0 |> 
    dplyr::bind_rows(
      step0 |>
        dplyr::group_by(reliability, contrast, assay, criterion) |>
        dplyr::reframe(
          subtype = "Total",
          n = sum(n),
          total = sum(total)
        )
    )
  
  step2 <- step1 |>  
    dplyr::select(-total) |> 
    tidyr::pivot_wider(names_from = criterion, values_from = n) |>
    dplyr::mutate(
      # `Broad - Nonlinear` = `Broad - Nonlinear` + `Nonlinear`
      `Broad - Nonlinear` = rowSums(
        dplyr::pick(`Broad - Nonlinear`, `Strict - Nonlinear`),
        na.rm = TRUE
      )
      
    ) |> 
    tidyr::pivot_longer(dplyr::contains("linear"), names_to = "criterion", values_to = "n") |> 
    dplyr::full_join(
      step1 |> dplyr::select(-n)
    ) |>
    dplyr::mutate(
      percent = scales::label_percent(accuracy = 1)(n / total),
      n_percent = paste0(n, " (",percent,")") |>
        stringr::str_remove(" \\(NA\\)") |>
        stringr::str_remove(" \\(0%\\)")
    )
  
  step2b <- step2 |> 
    dplyr::bind_rows(step2 |>
    dplyr::filter(assay %in% c("MN", "ELISA")) |>
    dplyr::group_by(reliability, subtype, contrast,criterion) |>
    dplyr::summarise(
      assay = "Non-HAI",
      n = sum(n, na.rm = TRUE),
      total = sum(total, na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      percent = paste0(round(100 * n / total), "%"),
      n_percent = paste0(n, " (", percent, ")")
    ))
  
  step3 <- step2b |> 
    dplyr::select(-n, -percent) |>
    tidyr::pivot_wider(names_from = criterion, values_from = c(n_percent)) |>
    tidyr::pivot_longer(dplyr::contains("linear")) |> 
    dplyr::mutate(
      criterion = paste0(contrast, "_", name) 
    ) |> 
    dplyr::select(-name) |> 
    tidyr::pivot_wider(names_from = contrast, values_from = total) |> 
    dplyr::group_by(subtype, reliability, assay) |> 
    tidyr::fill(c(Sigmoid, Spline), .direction = "updown") |> 
    dplyr::ungroup() |> 
    tidyr::pivot_wider(names_from = criterion, values_from = c(value)) |> 
    dplyr::arrange(assay, subtype) |> 
    dplyr::select(
      reliability,
      assay,
      subtype,
      `Sigmoid`,
      `Sigmoid_Broad - Nonlinear`,	`Sigmoid_Strict - Nonlinear`,	`Sigmoid_Strict - Linear`,
      `Spline`,
      `Spline_Broad - Nonlinear`,	`Spline_Strict - Nonlinear`, `Spline_Strict - Linear`
    )  |> 
    dplyr::mutate(
      assay = factor(assay, levels = c("HAI", "MN", "ELISA", "Non-HAI"))
    ) |> 
    dplyr::arrange(assay, subtype, dplyr::desc(reliability))
  
  function_tb <- function(tab){
    spline_cols <- grep("Spline_", names(tab))
    sigmoid_cols <- grep("Sigmoid_", names(tab)) 
    
    t <- flextable::flextable(tab) |>
      # set two-line header
      flextable::set_header_df(
        mapping = data.frame(
          col_keys = colnames(tab),
          line1 = c(rep("", 3), rep("Linear versus sigmoid", 4), rep("Linear versus spline", 4)),
          line2 = colnames(tab),
          stringsAsFactors = FALSE
        ),
        key = "col_keys"
      ) |>
      flextable::merge_h(part = "header") |>
      flextable::align(align = "center", part = "header") |>
      # nicer labels
      flextable::set_header_labels(
        subtype = "Subtype/ lineage",
        assay = "Assay",
        reliability = "Reliability",
        `Sigmoid` = "Total",
        `Sigmoid_Broad - Nonlinear` = "Nonlinear favored by broad criterion", #"# Models Mean\nΔ RMSE < 0"	
        `Sigmoid_Strict - Nonlinear` = "Nonlinear favored by strict criterion",  #"# Models 95% CI\nΔ RMSE < 0"
        `Sigmoid_Strict - Linear` = "Linear favored by strict criterion",
        `Spline` = "Total",
        `Spline_Broad - Nonlinear` = "Nonlinear favored by broad criterion",
        `Spline_Strict - Nonlinear` = "Nonlinear favored by strict criterion", 
        `Spline_Strict - Linear` = "Linear favored by strict criterion"
      ) |>
      # column widths
      # flextable::width(width = 1.2, j = 1) |>
      # flextable::width(width = 1, j = 2) |>
      flextable::width(width = 2, j = c(sigmoid_cols, spline_cols)
      ) |>
      flextable::theme_box() |>
      flextable::align(align = "center", part = "all") |>
      # bold entire last row where subtype == "Total"
      flextable::bold(i = ~ subtype == "Total", bold = TRUE, part = "body")
    
    return(t)
  }
  
  main_hai_tab <- step3 |> 
    dplyr::filter(reliability == "Main",
                  assay == "HAI") |> 
    function_tb() |> 
    flextable::delete_columns(j = c(1,2)) |>
    flextable::merge_h(part = "header") |>
    flextable::align(align = "center", part = "header") 
  
  spline_cols <- grep("Spline", names(step3))
  
  main_hai_sigmoid <- step3 |> 
    dplyr::filter(reliability == "Main",
                  assay == "HAI") |> 
    function_tb() |> 
    flextable::delete_columns(j = c(1, 2, spline_cols)) |>
    flextable::merge_h(part = "header") |>
    flextable::align(align = "center", part = "header") 
  
  sigmoid_cols <- grep("Sigmoid", names(step3))
  main_hai_spline <- step3 |> 
    dplyr::filter(reliability == "Main",
                  assay == "HAI") |> 
    function_tb() |> 
    flextable::delete_columns(j = c(1, 2, sigmoid_cols)) |>
    flextable::merge_h(part = "header") |>
    flextable::align(align = "center", part = "header") 
  
  main_non_hai_tab <- step3 |> 
    dplyr::filter(reliability == "Main",
                  assay != "HAI") |> 
    function_tb() |> 
    flextable::delete_columns(j = 1) |>
    flextable::merge_h(part = "header") |>
    flextable::align(align = "center", part = "header") 
  
  main_non_hai_sigmoid <- step3 |> 
    dplyr::filter(reliability == "Main",
                  assay != "HAI") |> 
    function_tb() |> 
    flextable::delete_columns(j = c(1, spline_cols)) |>
    flextable::merge_h(part = "header") |>
    flextable::align(align = "center", part = "header") 
  
  main_non_hai_spline <- step3 |> 
    dplyr::filter(reliability == "Main",
                  assay != "HAI") |> 
    function_tb() |> 
    flextable::delete_columns(j = c(1, sigmoid_cols)) |>
    flextable::merge_h(part = "header") |>
    flextable::align(align = "center", part = "header") 
  
  hai_reliability <- step3 |> 
    dplyr::filter(assay == "HAI") |>
    function_tb() |> 
    flextable::delete_columns(j = 2) |>
    flextable::merge_h(part = "header") |>
    flextable::align(align = "center", part = "header") 
  
  non_hai_reliability <- step3 |> 
    dplyr::filter(assay != "HAI") |>
    function_tb()
  
  # across constrast / assay
  
  x <- model_summary |> 
    dplyr::select(
      contrast, reliability, study, assay, 
      strain, vaccine_type, season,
      nobs,
      Broad, Strict
    ) |> 
    dplyr::left_join(strain_data)
  
  c <- x |> 
    tidyr::pivot_wider(names_from = contrast, values_from = c(Broad, Strict))
  
  c1 <- c |>
    dplyr::mutate(
      nonlinear_favored_strict = dplyr::case_when(
        Strict_Sigmoid == "No" & Strict_Spline == "No" ~ "Concordant, No",
        Strict_Sigmoid == "Yes" & Strict_Spline == "Yes" ~ "Concordant, Yes",
        Strict_Sigmoid  != Strict_Spline ~ "Discordant"
      ),
      nonlinear_favored_broad = dplyr::case_when(
        Broad_Sigmoid == "No" & Broad_Spline == "No" ~ "Concordant, No",
        Broad_Sigmoid == "Yes" & Broad_Spline == "Yes" ~ "Concordant, Yes",
        Broad_Sigmoid  != Broad_Spline ~ "Discordant"
      )
    )
  
  within_assay_strict <- c1 |> 
    tidyr::drop_na(nonlinear_favored_strict) |> 
    dplyr::group_by(
      reliability, assay, subtype, nonlinear_favored_strict
    ) |> 
    dplyr::reframe(
      mean_sample_size = round(mean(nobs), 2),
      n = dplyr::n(),
      count_with_mean = paste0(n, " (", mean_sample_size, ")")
    ) |> 
    dplyr::full_join(
      c1 |> 
        tidyr::drop_na(nonlinear_favored_strict) |> 
        dplyr::group_by(
          reliability, assay, nonlinear_favored_strict
        ) |> 
        dplyr::reframe(
          mean_sample_size = round(mean(nobs), 2),
          n = dplyr::n(),
          count_with_mean = paste0(n, " (", mean_sample_size, ")"),
          subtype = "Total"
        ) 
    ) |> 
    tidyr::pivot_wider(
      names_from = assay,
      values_from = c(count_with_mean, n, mean_sample_size)
    ) |> 
    dplyr::select(
      reliability, 
      subtype,
      nonlinear_favored_strict,
      dplyr::contains("count_with_mean")
    ) |>
    dplyr::rename(
      HAI = dplyr::any_of("count_with_mean_HAI"),
      MN = dplyr::any_of("count_with_mean_MN"),
      ELISA = dplyr::any_of("count_with_mean_ELISA")
    ) |> 
    tidyr::pivot_longer(
      c(-subtype, -reliability, -nonlinear_favored_strict), names_to = "assay",
      values_drop_na = T
    ) |> 
    dplyr::mutate(
      nonlinear_favored_strict = paste0(nonlinear_favored_strict, ", Strict")
    ) |> 
    tidyr::pivot_wider(
      names_from = nonlinear_favored_strict, 
      values_from = value,
      values_fill = "0"
    ) |> 
    dplyr::mutate(
      assay = factor(assay, levels = c("HAI", "MN", "ELISA"))
    ) |> 
    dplyr::arrange(assay) |> 
    dplyr::relocate(`Concordant, No, Strict`, .before = `Discordant, Strict`)
  
  within_assay_broad <- c1 |> 
    tidyr::drop_na(nonlinear_favored_broad) |> 
    dplyr::group_by(
      reliability, assay, subtype, nonlinear_favored_broad
    ) |> 
    dplyr::reframe(
      mean_sample_size = round(mean(nobs), 2),
      n = dplyr::n(),
      count_with_mean = paste0(n, " (", mean_sample_size, ")")
    ) |> 
    dplyr::full_join(
      c1 |> 
        tidyr::drop_na(nonlinear_favored_broad) |> 
        dplyr::group_by(
          reliability, assay, nonlinear_favored_broad
        ) |> 
        dplyr::reframe(
          mean_sample_size = round(mean(nobs), 2),
          n = dplyr::n(),
          count_with_mean = paste0(n, " (", mean_sample_size, ")"),
          subtype = "Total"
        ) 
    ) |> 
    tidyr::pivot_wider(
      names_from = assay,
      values_from = c(count_with_mean, n, mean_sample_size)
    ) |> 
    dplyr::select(
      reliability,
      subtype,
      nonlinear_favored_broad,
      dplyr::contains("count_with_mean")
    ) |>
    dplyr::rename(
      HAI = dplyr::any_of("count_with_mean_HAI"),
      MN = dplyr::any_of("count_with_mean_MN"),
      ELISA = dplyr::any_of("count_with_mean_ELISA")
    ) |> 
    tidyr::pivot_longer(
      c(-subtype, -reliability, -nonlinear_favored_broad), names_to = "assay",
      values_drop_na = T
    ) |> 
    dplyr::mutate(
      nonlinear_favored_broad = paste0(nonlinear_favored_broad, ", Broad")
    ) |> 
    tidyr::pivot_wider(
      names_from = nonlinear_favored_broad, 
      values_from = value,
      values_fill = "0"
    ) |> 
    dplyr::mutate(
      assay = factor(assay, levels = c("HAI", "MN", "ELISA"))
    ) |> 
    dplyr::arrange(assay) |> 
    dplyr::relocate(`Concordant, No, Broad`, .before = `Discordant, Broad`)
  
  within_assay <- within_assay_broad |>
    dplyr::full_join(within_assay_strict)
  
  function_across_contrasts <- function(within_assay, reliability_i) {
    within_assay <-  within_assay |> 
      dplyr::filter(reliability == reliability_i) |>
      dplyr::select(-reliability) 
    
    f <- within_assay |> 
      flextable::flextable() |>
      # set two-line header
      flextable::set_header_df(
        mapping = data.frame(
          col_keys = colnames(within_assay),
          line1 = c(rep("", 2), rep(paste0("Nonlinear favored in both contrasts by criterion? \n Counts (Mean sample size)"), 6)),
          line2 = c(rep("", 2), rep("Broad criterion", 3), rep("Strict criterion", 3)),
          line3 = colnames(within_assay),
          stringsAsFactors = FALSE
        ),
        key = "col_keys"
      ) |>
      flextable::merge_h(part = "header") |>
      # nicer labels
      flextable::set_header_labels(
        subtype = "Subtype",
        assay = "Assay",
        `Concordant, Yes, Broad` = "Both favored",
        `Concordant, No, Broad` = "Both not favored",
        `Discordant, Broad` = "Discordant",
        `Concordant, Yes, Strict` = "Both favored",
        `Concordant, No, Strict` = "Both not favored",
        `Discordant, Strict` = "Discordant"
      ) |>
      flextable::align(align = "center", part = "header") |>
      flextable::theme_box() |>
      flextable::align(align = "center", part = "all") |>
      # bold entire last row where subtype == "Total"
      flextable::bold(i = ~ subtype == "Total", bold = TRUE, part = "body")
    
    return(f)
  }
  
  across_contrasts_main <- function_across_contrasts(within_assay, "Main")
  across_contrasts_0.9 <- function_across_contrasts(within_assay, "0.9")
  across_contrasts_0.8 <- function_across_contrasts(within_assay, "0.8")
  
  
  d <- c1 |> 
    dplyr::select(
      -dplyr::contains("Probability"),
      -nonlinear_favored_strict,
      -nonlinear_favored_broad
    )
  
  e <- d |>
    dplyr::mutate(
      dplyr::across(dplyr::everything(), as.character)
    ) |>
    tidyr::pivot_longer(
      cols = c(dplyr::contains("Broad"), dplyr::contains("Strict"), nobs)
    ) |> 
    tidyr::pivot_wider(
      names_from = assay, 
      values_from = value
    ) 
  
  if ("ELISA" %in% names(e)) {
    
    e2 <- e |>
      dplyr::mutate(
        non_missing = rowSums(!is.na(as.data.frame(dplyr::across(-reliability:-name))))
      ) |>
      dplyr::filter(non_missing > 1, name != "nobs") |> 
      dplyr::mutate(
        Criterion = dplyr::if_else(stringr::str_detect(name, "Strict"), "Strict", "Broad"),
        Nonlinear = dplyr::if_else(stringr::str_detect(name, "Sigmoid"), "Sigmoid", "Spline"),
      ) |> 
      dplyr::select(-non_missing, -name) |>
      dplyr::mutate(
        Assays = dplyr::case_when(
          !is.na(HAI) & !is.na(MN) & !is.na(ELISA) ~ "HAI, MN, ELISA",
          !is.na(HAI) & !is.na(MN) ~ "HAI, MN",
          !is.na(HAI) & !is.na(ELISA) ~ "HAI, ELISA",
          !is.na(MN) & !is.na(ELISA) ~ "MN, ELISA",
          !is.na(HAI) ~ "HAI",
          !is.na(MN) ~ "MN",
          !is.na(ELISA) ~ "ELISA",
          TRUE ~ NA_character_
        ),
        nonlinear_favored = dplyr::case_when(
          Assays == "HAI, MN, ELISA" & HAI == "No" & MN == "No" & ELISA == "No" ~ "Concordant, No",
          Assays == "HAI, ELISA" & HAI == "No" & ELISA == "No" ~ "Concordant, No",
          Assays == "HAI, MN" & HAI == "No" & MN == "No" ~ "Concordant, No",
          Assays == "HAI, MN, ELISA" & HAI == "Yes" & MN == "Yes" & ELISA == "Yes" ~ "Concordant, Yes",
          Assays == "HAI, ELISA" & HAI == "Yes" & ELISA == "Yes" ~ "Concordant, Yes",
          Assays == "HAI, MN" & HAI == "Yes" & MN == "Yes" ~ "Concordant, Yes",
          Assays == "HAI, MN, ELISA" & (HAI != MN | MN != ELISA | HAI != ELISA) ~ "Discordant",
          Assays == "HAI, ELISA" & HAI != ELISA ~ "Discordant",
          Assays == "HAI, MN" & HAI != MN ~ "Discordant"
        )
      )
    
  } else {
    
    e2 <- e |>
      dplyr::mutate(
        non_missing = rowSums(!is.na(as.data.frame(dplyr::across(-reliability:-name))))
      ) |>
      dplyr::filter(non_missing > 1, name != "nobs") |> 
      dplyr::mutate(
        Criterion = dplyr::if_else(stringr::str_detect(name, "Strict"), "Strict", "Broad"),
        Nonlinear = dplyr::if_else(stringr::str_detect(name, "Sigmoid"), "Sigmoid", "Spline"),
      ) |> 
      dplyr::select(-non_missing, -name) |>
      dplyr::mutate(
        Assays = dplyr::case_when(
          !is.na(HAI) & !is.na(MN) ~ "HAI, MN",
          !is.na(HAI) ~ "HAI",
          !is.na(MN) ~ "MN",
          TRUE ~ NA_character_
        ),
        nonlinear_favored = dplyr::case_when(
          Assays == "HAI, MN" & HAI == "No" & MN == "No" ~ "Concordant, No",
          Assays == "HAI, MN" & HAI == "Yes" & MN == "Yes" ~ "Concordant, Yes",
          Assays == "HAI, MN" & HAI != MN ~ "Discordant"
        )
      )
    
  }
  
  e3 <- e2 |> 
    dplyr::group_by(
      reliability, subtype, Criterion, Nonlinear, Assays, nonlinear_favored
    ) |> 
    dplyr::count() |> 
    dplyr::ungroup() #|> 
  # tidyr::drop_na(nonlinear_favored)
  
  
  n1 <- e3 |> 
    dplyr::mutate(n = as.character(n)) |> 
    tidyr::unite(newcol, c(Assays,Nonlinear, Criterion), sep = "_") |> 
    tidyr::pivot_wider(names_from = newcol, values_from = n, values_fill = "-")  |>
    dplyr::mutate(
      Status = dplyr::case_when(
        stringr::str_detect(nonlinear_favored, "Concordant, Yes") ~ "Both favored",
        stringr::str_detect(nonlinear_favored, "Concordant, No") ~ "Both not favored",
        TRUE ~ nonlinear_favored
      )
    ) |> 
    dplyr::select(
      reliability,
      subtype, 
      # Nonlinear,
      "Agreement status across assays" = Status,
      dplyr::contains("Sigmoid_Broad"),
      dplyr::contains("Sigmoid_Strict"),
      dplyr::contains("Spline_Broad"),
      dplyr::contains("Spline_Strict")
    ) |> 
    dplyr::arrange(
      subtype, reliability, `Agreement status across assays`
    ) 
  
  sig_n <- sum(stringr::str_detect(names(n1), "Sigmoid"))
  spl_n <- sum(stringr::str_detect(names(n1), "Spline"))
  
  sig_broad_n <- sum(stringr::str_detect(names(n1), "Sigmoid_Broad"))
  sig_strict_n <- sum(stringr::str_detect(names(n1), "Sigmoid_Strict"))
  
  spl_broad_n <- sum(stringr::str_detect(names(n1), "Spline_Broad"))
  spl_strict_n <- sum(stringr::str_detect(names(n1), "Spline_Strict"))
  
  function_across_assays_both <- function(n1, reliability_i) {
    n1 <- n1 |> 
      dplyr::filter(reliability == reliability_i) |>
      dplyr::select(-reliability) 
    
    f <- n1 |> 
      flextable::flextable() |>
      # set two-line header
      flextable::set_header_df(
        mapping = data.frame(
          col_keys = colnames(n1),
          line1 = c(
            rep("", 2),
            rep("Linear versus sigmoid", sig_n), 
            rep("Linear versus spline", spl_n)
          ),
          line2 = c(rep("", 2), rep("Broad criterion", sig_broad_n), rep("Strict criterion", sig_broad_n), rep("Broad criterion", spl_broad_n), rep("Strict criterion", spl_broad_n)),
          line2 = colnames(n1),
          stringsAsFactors = FALSE
        ),
        key = "col_keys"
      ) |>
      flextable::merge_h(part = "header") |>
      # nicer labels
      flextable::set_header_labels(
        subtype = "Subtype",
        `HAI, MN_Spline_Broad` = "HAI, MN",
        `HAI, MN_Spline_Strict` = "HAI, MN",
        `HAI, MN, ELISA_Spline_Broad` = "HAI, MN, ELISA",
        `HAI, MN, ELISA_Spline_Strict` = "HAI, MN, ELISA",
        `HAI, ELISA_Spline_Broad` = "HAI, ELISA",
        `HAI, ELISA_Spline_Strict` = "HAI, ELISA",
        
        `HAI, MN_Sigmoid_Broad` = "HAI, MN",
        `HAI, MN_Sigmoid_Strict` = "HAI, MN",
        `HAI, MN, ELISA_Sigmoid_Broad` = "HAI, MN, ELISA",
        `HAI, MN, ELISA_Sigmoid_Strict` = "HAI, MN, ELISA",
        `HAI, ELISA_Sigmoid_Broad` = "HAI, ELISA",
        `HAI, ELISA_Sigmoid_Strict` = "HAI, ELISA"
      ) |>
      flextable::align(align = "center", part = "header") |>
      flextable::theme_box() |>
      flextable::align(align = "center", part = "all")
    
    return(f)
  }
  
  across_assays_both_main <- function_across_assays_both(n1, "Main")
  across_assays_both_0.9 <- function_across_assays_both(n1, "0.9")
  across_assays_both_0.8 <- function_across_assays_both(n1, "0.8")
  
  across_contrasts_main <- function_across_contrasts(within_assay, "Main")
  across_contrasts_0.9 <- function_across_contrasts(within_assay, "0.9")
  across_contrasts_0.8 <- function_across_contrasts(within_assay, "0.8")
  
  
  return(
    list(
      "model-list" = model_summary,
      "model-table" = step3,
      "hai-reliability" = hai_reliability,
      "non-hai-reliability" = non_hai_reliability,
      
      "hai-main-both" = main_hai_tab,
      "hai-main-sigmoid" = main_hai_sigmoid,
      "hai-main-spline" = main_hai_spline,
      
      "non-hai-main-both" = main_non_hai_tab,
      "non-hai-main-sigmoid" = main_non_hai_sigmoid,
      "non-hai-main-spline" = main_non_hai_spline,
      "sample-size-plot" = plot1,
      
      "across-contrasts-main" = across_contrasts_main,
      "across-contrasts-0.9" = across_contrasts_0.9,
      "across-contrasts-0.8" = across_contrasts_0.8,
      "across-assays-both-main" = across_assays_both_main,
      "across-assays-both-0.9" = across_assays_both_0.9,
      "across-assays-both-0.8" = across_assays_both_0.8
    )
  )
  
}

save_model_support1 <- function(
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
    "{model_prefix}-model-support-{prior_intercept}-{reliability}{suffix}"
  )
  
  # ---- Save short list ----
  short_list_path <- here::here(
    "results/output",
    glue::glue("{model_prefix}-model-support-table-{prior_intercept}-{reliability}.rds")
  )
  
  readr::write_rds(
    tables$"model-table",
    short_list_path
  )
  
  readr::write_rds(
    tables$"model-list",
    here::here(
      "results/output",glue::glue(file_prefix, ".rds"))
  )
  
  # ---- Save model summary data ----
  summary_path <- here::here(
    out_dir,
    glue::glue("table-{file_prefix}-summary.rds")
  )
  
  readr::write_rds(
    tables$"model-table",
    summary_path
  )
  
  # ---- Save flextables ----
  # These are the flextable objects returned by function_new_model_table()
  flextable_names <- c(
    "hai-reliability",
    "non-hai-reliability",
    "hai-main-both",
    "non-hai-main-both",
    "hai-main-sigmoid",
    "hai-main-spline",
    "non-hai-main-both",
    "non-hai-main-sigmoid",
    "non-hai-main-spline"
  )
  
  flextable_names2 <- c(
    "across-contrasts-main",
    "across-contrasts-0.9",
    "across-contrasts-0.8",
    "across-assays-both-main",
    "across-assays-both-0.9",
    "across-assays-both-0.8"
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
      
      # Set image width based on table type
      vwidth_i <- if (table_name %in% c(
        "hai-reliability",
        "non-hai-reliability"
      )) {
        1000
      } else {
        750
      }
      
      # Save PNG
      webshot2::webshot(
        tbl_html,
        tbl_png,
        vwidth = vwidth_i,
        vheight = 600,
        delay = 2,
        zoom = 3
      )
      
      # Remove temporary HTML
      unlink(tbl_html)
      
      # Return output paths
      list(
        rds = rds_path,
        png = tbl_png
      )
    }
  )
  
  across_table_paths <- purrr::map(
    flextable_names2,
    function(table_name) {
      
      ft <- tables[[table_name]]
      file_prefix2 <- stringr::str_remove(file_prefix, "-all")
      
      path <- here::here(
        out_dir,
        glue::glue("table-{file_prefix2}-{table_name}{suffix}")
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
      
      # Set image width based on table type
      vwidth_i <- if (table_name == "across-contrasts") {
        750
      } else {
        900
      }
      
      # Save PNG
      webshot2::webshot(
        tbl_html,
        tbl_png,
        vwidth = vwidth_i,
        vheight = 600,
        delay = 2,
        zoom = 3
      )
      
      # Remove temporary HTML
      unlink(tbl_html)
      
      # Return output paths
      list(
        rds = rds_path,
        png = tbl_png
      )
    }
  )
  
  names(table_paths) <- flextable_names
  
  plot_path <- here::here(out_dir, glue::glue("fig-{model_prefix}-model-support-plot{suffix}.png"))
  
  ggplot2::ggsave(
    filename = plot_path,
    plot = tables$"sample-size-plot",
    width = 12,
    height = 9,
    dpi = 600
  )
  
  # ---- Return all output paths ----
  list(
    short_list = short_list_path,
    model_summary = summary_path,
    tables = table_paths,
    plot = plot_path
  )
}


# new_tables <- function_table_model_support_all(
#   ti_posterior_delta_summary_1 = ti_posterior_delta_summary_cauchy_1,
#   ti_posterior_delta_summary_0.9 = ti_posterior_delta_summary_cauchy_0.9,
#   ti_posterior_delta_summary_0.8 = ti_posterior_delta_summary_cauchy_0.8,
#   strain_data = strain_data,
#   prior_intercept = "cauchy"
# )
# 
# # new_tables |>  names() 
# saved_outputs <- save_model_support1(
#   # manuscript_model_summary = manuscript_model_summary,
#   tables = new_tables,
#   model_prefix = "pre-ti",
#   reliability = "all",
#   prior_intercept = "cauchy"
#   
# )
# 
# targets::tar_load(ti_posterior_delta_summary_sens)
# new_tables1 <- function_table_model_support_all(
#   ti_posterior_delta_summary_1 = ti_posterior_delta_summary_sens,
#   ti_posterior_delta_summary_0.9 = NULL,
#   ti_posterior_delta_summary_0.8 = NULL,
#   strain_data = strain_data,
#   prior_intercept = "cauchy",
#   sens = T
# )
# new_tables1$"hai-reliability"
# new_tables1$"non-hai-reliability"
# new_tables1$"hai-main-both"
# new_tables1$"non-hai-main-both"
# 
# saved_outputs <- save_model_support1(
#   # manuscript_model_summary = manuscript_model_summary,
#   tables = new_tables1,
#   model_prefix = "pre-ti",
#   reliability = "lod",
#   sensitivity = T,
#   prior_intercept = "cauchy",
#   
# )
