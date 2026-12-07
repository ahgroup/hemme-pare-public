run_full_lod_analysis <- TRUE # use FALSE if you want to compile pre-computed models

# load packages ---- 
library(renv) # for version control
# library(remotes)
# library(pak) # for installing packages from GitHub
library(targets) # pipeline toolkit for reproducible workflows in R
library(tarchetypes) # pre-built target templates for 'targets' workflows
library(parallel) # parallel computing
library(crew) # provides parallel workers for distributed computing

library(here) # manage relative file paths
library(readr) # import and export of files

library(glue) # interpolates strings using {variables}
library(stringr) # consistent string manipulation functions
library(tibble) # modern data frame with better printing and subsetting
library(tidyr) # reshape and tidy data
library(purrr) # functionalprogramming with lists and vectors
library(dplyr) # data manipulation with verbs like filter, mutate, summarize

library(yaml) # parse and generate YAML files
library(knitr) # generate dynamic reports
library(rlang) # tools for programming with R and tidy evaluation
library(stats) # base R statistical functions
library(splines2) # create natural for modeling (essential for recipes::step_spline_natural)
library(parsnip) # unified interface for modeling across engines
library(workflows) # combine preprocessing and models into workflows
library(workflowsets) # organize multiple model workflows
library(rsample) # resampling methods for model validation
library(hardhat) # tools for preprocessing and validating models
library(dials) # manage tuning parameters for models
library(recipes) # data preprocessing pipelines
library(tune) # hyperparameter tuning of models
library(infer) # tidy statistical inference framework
library(tidyposterior) # Bayesian comparison of models using resampling
library(numDeriv) # accurate numerical derivatives
library(rstanarm) # Bayesian regression modeling via Stan
library(broom) # tidy model outputs into data frames

library(flextable) # make tables
library(tidyselect) # helpers for selecting variables in tidyverse workflows
library(gtable) # layout tools for arranging graphical objects (grobs)
library(patchwork) # compose multiple ggplots into a single layout
library(shadowtext) # adds shadowed text to ggplot plots for clarity
library(ggplot2) # data visualization

# load all functions ----
## get the names of scripts
r_scripts <- list.files(
  path = here::here("R"),
  pattern = "\\.R$",
  full.names = TRUE,
  recursive = TRUE
)

## load in the scripts ----
purrr::walk(r_scripts, source)

# set target options ----
targets::tar_option_set(
  storage = "worker",
  retrieval = "worker",
  controller = crew::crew_controller_local(
    workers = parallel::detectCores() - 2,
    seconds_idle = 60
  )
)

study_splits <- tibble::tibble(split_group = 1:14)

model_prefix <- "pre-ti"

lod_reliability_values <- 1
list(
  # load data (individual level) ---
  targets::tar_target(
    name = pare_data_sens,
    command = readr::read_rds(here::here("data/pare-data.Rds")) |>
      dplyr::filter(
        c((study == "SysFlu" & 
             pretiter_log2 %in% c(2:12) &  # use only pre-titers within the LOD for SysFlu LLOD 20
             posttiter_log2 %in% c(2:12))) | 
          c(study != "SysFlu" & 
              assay %in% c("HAI", "MN") &
              pretiter_log2 %in% c(1:11) & # use only pre-titers within the LOD for LLOD 10
              posttiter_log2 %in% c(1:11)
          )# use only post-titers within the LOD
      ) |>
      tidyr::drop_na(titer_increase_log2), # remove any missing data,,
    format = "rds"
  ),
  
  targets::tar_target(
    pare_data_nested_sens,
    {
      data_nested <- function_data_nest(pare_data_sens, lod_reliability_values) |> 
        dplyr::filter(reliability == 1)
      
      readr::write_rds(
        data_nested, here::here("data/pare-data-nested-sens.rds")
      )
      
      data_nested
    },
    format = "rds"
  ),
  
  # generate geometric mean titer table ----
  targets::tar_target(
    name = gmt_table_sens,
    {
      gmt_tbl <- pare_data_nested_sens |>
        dplyr::select(data) |>
        tidyr::unnest(data) |> 
        function_csv_gmt(results_dirs)
      
      # write csv
      readr::write_csv(
        gmt_tbl,
        here::here("results/csv-tables/table-geometric-mean-titer-sens.csv")
      )
      
      gmt_tbl
    },
    format = "rds"
  ),
  
  # set titer scales for each assay for plots----
  targets::tar_target(
    name = titer_scales_sens,
    command = function_plot_titer_scales(pare_data_sens),
    format = "rds"
  ),
  
  # generate object of strain information (type, subtype, strain, strain_short, etc) ----
  targets::tar_target(
    name = strain_data_sens,
    command = function_data_strain(pare_data_sens),
    format = "rds"
  ),
  
  ## fit models ----
  ### run pre-ti models across 14 splits ----
  tarchetypes::tar_map(
    values = study_splits,
    names = split_group,  # target names will be safe_name values
    targets::tar_target(
      ti_sens,
      {
        if (run_full_lod_analysis == TRUE)  {
          
          # filter by the study string directly
          study_data <- pare_data_nested_sens |>
            dplyr::filter(
              .data[["split_group"]] == split_group
            )
          
          # parsnips for sigmoid
          nonlinear_reg <- setup_nonlinear_reg()
          
          model_fit <- function_model_orchestrate(
            study_data = study_data |>
              dplyr::mutate(
                data = purrr::map(
                  data,
                  ~ tidyr::drop_na(.x, titer_increase_log2)
                )
              ), # remove any missing data,
            split_group = split_group,
            model_prefix = model_prefix,
            x_var = "pretiter_log2",
            y_var = "titer_increase_log2",
            max_deg_free = 6L, # for ncs model tuning
            nonlinear_reg = nonlinear_reg, # parsnips for sigmoid
            function_nls_preds = function_nls_preds, # predictions for sigmoid model
            sigmoid_formula = as.formula(
              "titer_increase_log2 ~ d + (a - d)/(1 + (pretiter_log2/c)^b)"
            ) # formula for sigmoid model
          )
          
          model_fit_path <- here::here(
            "results/output",
            paste0(model_prefix,"-", split_group, "-sens.rds.xz")
          )
          
          saveRDS(
            model_fit$results, 
            file = model_fit_path, 
            compress = "xz"
          )
          
          model_fit # return as target value
        } else {
          
          return(NULL)
          
        }
      }
    )
  ),
  
  ### combine all pre-ti models into one ----
  targets::tar_target(
    ti_sens,
    {
      combined <- function_model_combine(
        models = list(
          ti_sens_1, ti_sens_2, ti_sens_3, ti_sens_4, ti_sens_5, ti_sens_6,
          ti_sens_7, ti_sens_8, ti_sens_9, ti_sens_10, ti_sens_11, ti_sens_12,
          ti_sens_13, ti_sens_14
        ),
        model_prefix = model_prefix,
        results_dirs = NULL,
        sensitivity = TRUE
      )
      
      saveRDS(
        combined,
        file = here::here(
          "results/large-files",
          glue::glue("{model_prefix}-models-all-sens.rds.xz")
        ),
        compress = "xz"
      )
      
      combined # return as target value
      
    },
    format = "rds"
  ),
  
  ## collect model outputs----
  targets::tar_target(
    ti_tidy_sens,
    {
      tidy <- function_extract_tidy(ti_sens, results_dirs = NULL)
      
      readr::write_rds(
        tidy,
        here::here(
          "results/output", 
          glue::glue("{model_prefix}-models-tidy-sens.rds")
        )
      )
      
      tidy # return as target value
      
    },
    format = "rds"
  ),
  
  
  ### extract cv rmse estimates ----
  targets::tar_target(
    ti_cv_rmses_sens,
    {
      model_cv_rmses <- function_extract_cv_rmse(ti_sens, results_dirs = NULL)
      
      model_cv_rmses |>
        dplyr::mutate(
          model = factor(
            model,
            labels = c("Linear" , "Sigmoid", "Natural cubic spline (DF)")
          )
        ) |>
        readr::write_rds(here::here("results/output", glue::glue("{model_prefix}-models-cv-rmses-sens.rds")))
      
      model_cv_rmses # return as target value
      
    },
    format = "rds"
  ),
  
  ### cv rmse summary table ----
  targets::tar_target(
    ti_cv_rmse_summary_sens,
    {
      cv_rmse_summary <- function_csv_cv_rmse_summary(
        ti_cv_rmses_sens, 
        results_dirs = NULL
      )
      
      # write csv
      readr::write_csv(
        cv_rmse_summary, 
        here::here(
          "results/csv-tables", 
          glue::glue("table-{model_prefix}-cv-rmse-sens.csv")
        )
      )
      
      cv_rmse_summary # return as target value
      
    },
    format = "rds"
  ),
  
  # ### model support summary ----
  targets::tar_target(
    ti_cv_rmse_model_summary_sens,
    {
      cv_rmse_model_summary <- function_make_cv_rmse_model_summary(
        ti_cv_rmses_sens,
        results_dirs = NULL
      )
      
      readr::write_rds(
        cv_rmse_model_summary,
        here::here(
          "results/output", 
          glue::glue("{model_prefix}-cv-rmse-models-summary-sens.rds")
        )
      )
      
      cv_rmse_model_summary # return as target value
      
    },
    format = "rds"
  ),
  
  ### extract summary of posterior rmse difference estimates ----
  
  ### extract posterior rmse difference estimates ----
  targets::tar_target(
    ti_posterior_delta_sens,
    {
      model_posterior_delta <- function_extract_posterior_delta(
        ti_sens,
        results_dirs = NULL,
        posterior_delta = "posterior_delta_cauchy"
      )
      
      saveRDS(
        model_posterior_delta,
        here::here(
          "results/output",
          glue::glue("{model_prefix}-posterior-delta-sens.rds.xz")
        ),
        compress = "xz"
      )
      
      model_posterior_delta
    },
    format = "rds"
  ),
  
  targets::tar_target(
    ti_posterior_rmse_summary_sens,
    {
      model_posterior_rmse_summary <- function_extract_posterior_rmse_summary(
        ti_sens,
        results_dirs = NULL,
        rmse_posterior_summary = "rmse_posterior_summary_cauchy"
      )

      readr::write_rds(
        model_posterior_rmse_summary,
        here::here(
          "results/output",
          glue::glue("{model_prefix}-posterior-rmse-summary-sens.rds")
        )
      )

      model_posterior_rmse_summary # return as target value

    },
    format = "rds"
  ),
  
  ### posterior rmse contrast summary ----
  targets::tar_target(
    ti_posterior_delta_summary_sens,
    {
      model_posterior_delta_summary <- function_extract_posterior_delta_summary(
        ti_sens,
        results_dirs = NULL,
        posterior_delta_summary = "posterior_delta_summary_cauchy"
      )
      
      readr::write_rds(
        model_posterior_delta_summary,
        here::here(
          "results/output", 
          glue::glue("{model_prefix}-posterior-delta-summary-sens.rds")
        )
      )
      
      model_posterior_delta_summary # return as target value
      
    },
    format = "rds"
  ),
  
  # ### model support summary ----
  targets::tar_target(
    ti_posterior_rmse_delta_summary_sens,
    {
      model_posterior_rmse_delta_summary <- function_posterior_rmse_delta_summary(
        ti_posterior_rmse_summary_sens,
        ti_posterior_delta_summary_sens,
        results_dirs = NULL
      )
      
      readr::write_rds(
        model_posterior_rmse_delta_summary,
        here::here(
          "results/output", 
          glue::glue("{model_prefix}-model-posterior-rmse-delta-summary-sens.rds")
        )
      )
      
      model_posterior_rmse_delta_summary # return as target value
      
    },
    format = "rds"
  ),
  
  ## table of posterior rmse ----
  targets::tar_target(
    ti_posterior_rmse_sens,
    {
      table_posterior_rmse <- function_csv_posterior_rmse(
        ti_posterior_rmse_delta_summary_sens, 
        results_dirs = NULL
      )
      
      # write csv
      readr::write_csv(
        table_posterior_rmse, 
        here::here(
          "results/csv-tables",
          glue::glue("table-{model_prefix}-posterior-rmse-sens.csv")
        )
      )
      
      table_posterior_rmse # return as target value
      
    },
    format = "rds"
  ),
  
  ## model support summary ----
  targets::tar_target(
    ti_model_summary_sens,
    {
      model_summary <- function_make_model_summary(
        ti_posterior_delta_summary_sens, 
        results_dirs = NULL
      )
      
      # write rds
      readr::write_rds(
        model_summary,
        here::here(
          "results/output",
          glue::glue("{model_prefix}-models-summary-sens.rds")
        )
      )
      
      model_summary # return as target value
      
    },
    format = "rds"
  ),
  
  # plots ----
  ### model support summary ----  
  targets::tar_target(
    ti_data_preds_sens,
    {
      cv_nested <- ti_cv_rmse_model_summary_sens |>
        tidyr::nest(
          cv_rmse_model_summary = c(model, opt_deg_free, paste_cv_rmse)
        )
      
      ti_data_preds <- ti_sens |>
        dplyr::mutate(
          preds = purrr::map(model, "mod_preds")
        ) |> 
        dplyr::select(-model) |>
        dplyr::left_join(
          cv_nested,
          by = c("study", "assay", "strain", "vaccine_type", "season")
        )
      
      ti_data_preds # return as target value
      
    },
    format = "rds"
  ),
  
  # manuscript ----
  ### model contrast results for manuscript----
  # targets::tar_target(
  #   ti_manuscript_model_summary_sens,
  #   {
  #     manuscript_model_summary <- function_manuscript_model_support(
  #       ti_model_summary_sens, 
  #       strain_data_sens, 
  #       model_prefix,
  #       results_dirs = NULL
  #     )
  #     
  #     manuscript_model_summary # return as target value
  #     
  #   },
  #   format = "rds"
  # ),
  # 
  # targets::tar_target(
  #   ti_manuscript_model_summary_save_sens,
  #   {
  #     save_model_support(
  #       manuscript_model_summary = ti_manuscript_model_summary_sens,
  #       tables = list(
  #         "sigmoid-hai" = ti_manuscript_model_summary_sens$fin_sigmoid_hai,
  #         "sigmoid-non-hai" = ti_manuscript_model_summary_sens$fin_sigmoid_non_hai,
  #         "spline-hai" = ti_manuscript_model_summary_sens$fin_spline_hai,
  #         "spline-non-hai" = ti_manuscript_model_summary_sens$fin_spline_non_hai
  #       ),
  #       model_prefix = model_prefix,
  #       out_dir = "results/manuscript",
  #       sensitivity = TRUE,
  #       reliability = 1,
  #       prior_intercept = "cauchy"
  #     )ti_posterior_delta_summary_sens
  #     
  #     NULL
  #     
  #   },
  #   format = "file"
  # ),
  # 
  targets::tar_target(
    ti_manuscript_table_model_summary_sens,
    {
      manuscript_model_summary <- function_table_model_support_all(
        ti_posterior_delta_summary_1 = ti_posterior_delta_summary_sens,
        ti_posterior_delta_summary_0.9 = NULL,
        ti_posterior_delta_summary_0.8 = NULL,
        strain_data = strain_data_sens,
        prior_intercept = "cauchy",
        sens = T
      )
      
      save_model_support1(
        tables = manuscript_model_summary,
        model_prefix = "pre-ti",
        reliability = "lod",
        prior_intercept = "cauchy",
        sensitivity = T
        
      )
      
      manuscript_model_summary # return as target value
    },
    format = "rds"
  ),
  
  targets::tar_target(
    ti_manuscript_table_primary_lod_support,
    {
      # primary_support <- readr::read_rds(ti_primary_support_rds)
      # lod_support <- ti_manuscript_table_model_summary_sens[["model-list"]]
      primary_support <- ti_manuscript_table_model_summary[["model-list"]]
      lod_support <- ti_manuscript_table_model_summary_sens[["model-list"]]
      
      table_data <- dplyr::bind_rows(
        Primary = primary_support,
        LOD = lod_support,
        .id = "analysis"
      ) |>
        dplyr::filter(
          reliability == "Main",
          assay %in% c("HAI", "MN"),
          contrast %in% c("Sigmoid", "Spline"),
          Broad %in% c("Yes", "No"),
          Strict %in% c("Yes", "No")
        ) |>
        dplyr::summarise(
          evaluable = dplyr::n(),
          broad = sum(Broad == "Yes"),
          strict = sum(Strict == "Yes"),
          .by = c(analysis, assay, contrast)
        ) |>
        dplyr::mutate(
          broad = paste0(broad, "/", evaluable),
          strict = paste0(strict, "/", evaluable)
        ) |>
        dplyr::select(-evaluable) |>
        tidyr::pivot_wider(
          names_from = analysis,
          values_from = c(broad, strict),
          names_glue = "{analysis}_{.value}"
        ) |>
        dplyr::arrange(
          match(assay, c("HAI", "MN")),
          match(contrast, c("Sigmoid", "Spline"))
        ) |>
        dplyr::transmute(
          assay_contrast = paste(assay, "-", contrast),
          primary_broad = Primary_broad,
          lod_broad = LOD_broad,
          primary_strict = Primary_strict,
          lod_strict = LOD_strict
        )
      
      table_data |>
        flextable::flextable() |>
        flextable::set_header_labels(
          assay_contrast = "Assay and contrast",
          primary_broad = "Primary Broad",
          lod_broad = "LOD Broad",
          primary_strict = "Primary Strict",
          lod_strict = "LOD Strict"
        ) |>
        flextable::theme_box() |>
        flextable::align(j = 1:5, align = "center", part = "all")
    },
    format = "rds"
  ),
  targets::tar_target(
    ti_manuscript_table_primary_lod_support_files,
    {
      output_dir <- "results/manuscript"
      fs::dir_create(output_dir)
      
      rds_path <- file.path(output_dir, "table-pre-ti-model-support-primary-lod.rds")
      png_path <- file.path(output_dir, "table-pre-ti-model-support-primary-lod.png")
      
      support_table <- ti_manuscript_table_primary_lod_support
      
      readr::write_rds(support_table, rds_path)
      flextable::save_as_image(support_table, path = png_path)
      
      c(rds_path, png_path)
    },
    format = "file"
  ),
  # remove all 'lib' directories inside "results" folder that result from webshot2
  targets::tar_target(
    cleanup_lib_dirs_sens,
    {
      # perform cleanup
      function_dirs_remove_lib(
        tables = list(
          ti_manuscript_model_summary_save_sens,
          ti_across_assay_contrasts_table_save_sens,
          ti_cv_rmse_summary_sens,
          ti_posterior_rmse_sens,
          ti_cv_rmse_table_supplement_sens,
          sigmoid_parameter_table_sens
        )
      )
      
      NULL # return NULL
      
    }
  )
)
