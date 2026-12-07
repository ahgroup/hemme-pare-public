run_full_analysis <- TRUE # use FALSE if you want to compile pre-computed models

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
library(purrr) # functional programming with lists and vectors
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
# library(gghalves) # plots showing half of the data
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
  ),
  seed = 1234
)

study_splits <- tibble::tibble(split_group = 1:14)

model_prefix <- "pre-ti"

reliability_values <- c(0.8, 0.9, 1)
prior_intercept <- c("cauchy"#, # default
  # "normal",
  # "gamma",
  #"ss_cauchy"
)

study_reliability <- tidyr::crossing(
  study_splits,
  reliability = reliability_values
)

main_targets <- list(
  # make results directories ---
  targets::tar_target(
    name = results_dirs,
    command = function_dirs_create_results(pare_data)
  ),
  
  # load data (individual level) ---
  targets::tar_target(
    name = pare_data,
    command = readr::read_rds(here::here("data/pare-data.Rds")),
    format = "rds"
  ),
  
  targets::tar_target(
    pare_data_nested_reliability,
    {
      data_nested <- function_data_nest(pare_data, reliability_values)
      
      readr::write_rds(data_nested, here::here("data/pare-data-nested-reliability.rds"))
      
      data_nested
    },
    format = "rds"
  ),
  
  # generate two concept figures: 1 potential shapes of PARE; 2 impact of varying sigmoid parameters ----
  targets::tar_target(
    name = concept_figures,
    command = function_plot_concept_figures(results_dirs, out_dir = "results/manuscript"),
    format = "rds"
  ),
  
  # generate object of strain information (type, subtype, strain, strain_short, etc) ----
  targets::tar_target(
    name = strain_data,
    command = function_data_strain(pare_data),
    format = "rds"
  ),
  
  # load WHO vaccine recommendations
  targets::tar_target(
    name = who_vaccine_reccs,
    command = readr::read_rds(here::here("data/who-vaccine-recommendation-data.Rds")),
    format = "rds"
  ),
  
  # generate a table of WHO vaccine recommendations
  targets::tar_target(
    name = who_vaccine_reccs_table,
    command = function_table_who_recommendation(pare_data, who_vaccine_reccs, results_dirs,
                                                out_dir = "results/manuscript"),
    format = "rds"
  ),
  
  # generate a table of assay strains used in studies
  targets::tar_target(
    name = strains_table,
    command = function_table_strains(pare_data, results_dirs, out_dir = "results/manuscript"),
    format = "rds"
  ),

  # generate a summary table of details of each study
  targets::tar_target(
    name = study_summary_table,
    command = function_table_study_summary(pare_data_nested_reliability, results_dirs, out_dir = "results/manuscript"),
    format = "rds"
  ),

  # generate tables for counts of sample ----
  targets::tar_target(
    name = sample_pairs_table,
    command = pare_data_nested_reliability |>
      function_table_sample_pairs(results_dirs, out_dir = "results/manuscript"),
    format = "rds"
  ),

  # generate distribution plots (boxplot, density, and points)----
  targets::tar_target(
    name = distribution_plots,
    command = pare_data_nested_reliability |> 
      dplyr::filter(reliability == 1) |> 
      dplyr::select(data) |> 
      tidyr::unnest(data) |> 
      function_plot_distribution(strain_data, results_dirs),
    format = "rds"
  ),

  # generate geometric mean titer table ----
  targets::tar_target(
    name = gmt_table,
    {
      gmt_tbl <- pare_data_nested_reliability |> 
        dplyr::filter(reliability == 1) |> 
        dplyr::select(data) |> 
        tidyr::unnest(data) |> 
        function_csv_gmt(results_dirs)

      # write csv
      readr::write_csv(
        gmt_tbl,
        here::here("results/csv-tables/table-geometric-mean-titer.csv")
      )

      gmt_tbl
    },
    format = "rds"
  ),
  
  combined_values <- tibble::tibble(
    reliability = reliability_values,
    model_1  = rlang::syms(paste0("ti_reliability_", reliability_values, "_1")),
    model_2  = rlang::syms(paste0("ti_reliability_", reliability_values, "_2")),
    model_3  = rlang::syms(paste0("ti_reliability_", reliability_values, "_3")),
    model_4  = rlang::syms(paste0("ti_reliability_", reliability_values, "_4")),
    model_5  = rlang::syms(paste0("ti_reliability_", reliability_values, "_5")),
    model_6  = rlang::syms(paste0("ti_reliability_", reliability_values, "_6")),
    model_7  = rlang::syms(paste0("ti_reliability_", reliability_values, "_7")),
    model_8  = rlang::syms(paste0("ti_reliability_", reliability_values, "_8")),
    model_9  = rlang::syms(paste0("ti_reliability_", reliability_values, "_9")),
    model_10 = rlang::syms(paste0("ti_reliability_", reliability_values, "_10")),
    model_11 = rlang::syms(paste0("ti_reliability_", reliability_values, "_11")),
    model_12 = rlang::syms(paste0("ti_reliability_", reliability_values, "_12")),
    model_13 = rlang::syms(paste0("ti_reliability_", reliability_values, "_13")),
    model_14 = rlang::syms(paste0("ti_reliability_", reliability_values, "_14"))
  ),
  
  prior_model_values <- tidyr::crossing(
    prior_intercept = prior_intercept,
    reliability = reliability_values
  ) |>
    dplyr::mutate(
      prior_intercept_reliability = paste0(prior_intercept, "_", reliability),
      
      # Prior- and reliability-specific targets
      posterior_rmse = rlang::syms(
        paste0("ti_posterior_rmse_", prior_intercept, "_", reliability)
      ),
      posterior_rmse_summary = rlang::syms(
        paste0("ti_rmse_posterior_summary_", prior_intercept, "_", reliability)
      ),
      posterior_delta = rlang::syms(
        paste0("ti_posterior_delta_", prior_intercept, "_", reliability)
      ),
      posterior_delta_summary = rlang::syms(
        paste0("ti_posterior_delta_summary_", prior_intercept, "_", reliability)
      ),
      posterior_rmse_delta_summary = rlang::syms(
        paste0("ti_posterior_rmse_delta_summary_", prior_intercept, "_", reliability)
      ),
      model_summary = rlang::syms(
        paste0(
          "ti_model_summary_", prior_intercept, "_", reliability
        )
      ),
      
      manuscript_table_model_summary = rlang::syms(
        paste0(
          "ti_manuscript_table_model_summary_", prior_intercept, "_", reliability
        )
      ),
      across_assay_contrasts_table = rlang::syms(
        paste0(
          "ti_across_assay_contrasts_table_", prior_intercept, "_", reliability
        )
      )
    ),
  
  model_values <- tibble::tibble(
    reliability = reliability_values,
    combined = rlang::syms(
      paste0(
        "ti_reliability_",
        reliability_values
      )
    ),
    ti_model = rlang::syms(
      paste0(
        "ti_reliability_",
        reliability_values
      )
    ),
    ti_tidy = rlang::syms(
      paste0(
        "ti_tidy_reliability_",
        reliability_values
      )
    ),
    cv_rmses = rlang::syms(
      paste0(
        "ti_cv_rmses_reliability_",
        reliability_values
      )
    ),
    cv_rmse_summary = rlang::syms(
      paste0(
        "ti_cv_rmse_summary_reliability_",
        reliability_values
      )
    ),
    cv_rmse_model_summary = rlang::syms(
      paste0(
        "ti_cv_rmse_model_summary_reliability_",
        reliability_values
      )
    ),
    data_preds = rlang::syms(
      paste0(
        "ti_data_preds_reliability_",
        reliability_values
      )
    ),
    plot_key = rlang::syms(
      paste0(
        "plot_key_reliability_",
        reliability_values
      )
    ),
    posterior_rmse = rlang::syms(
      paste0(
        "ti_posterior_rmse_cauchy_",
        reliability_values
      )
    ),
    posterior_delta = rlang::syms(
      paste0(
        "ti_posterior_delta_cauchy_",
        reliability_values
      )
    ),
    posterior_delta_summary = rlang::syms(
      paste0(
        "ti_posterior_delta_summary_cauchy_",
        reliability_values
      )
    ),
    model_summary = rlang::syms(
      paste0(
        "ti_model_summary_cauchy_",
        reliability_values
      )
    )
    ##
  ),
  
  # set titer scales for each assay for plots----
  targets::tar_target(
    name = titer_scales_reliability,
    command = function_plot_titer_scales_reliability(pare_data_nested_reliability),
    format = "rds"
  ),
  
  # fit models ----
  ## run pre-ti models across split groups and reliability values ----
  tarchetypes::tar_map(
    values = study_reliability,
    names = c(reliability, split_group),
    
    targets::tar_target(
      ti_reliability,
      {
        
        if (run_full_analysis == TRUE) {
          
          # Filter to the current split and reliability
          study_data <- pare_data_nested_reliability |>
            dplyr::filter(
              .data[["split_group"]] == split_group,
              .data[["reliability"]] == reliability
            )
          
          # Remove observations with missing outcome
          study_data <- study_data |>
            dplyr::mutate(
              data = purrr::map(
                data,
                ~ tidyr::drop_na(.x, titer_increase_log2)
              )
            )
          
          # Set up nonlinear regression
          nonlinear_reg <- setup_nonlinear_reg()
          
          # Fit models
          model_fit <- function_model_orchestrate(
            study_data = study_data,
            split_group = split_group,
            model_prefix = model_prefix,
            x_var = "pretiter_log2",
            y_var = "titer_increase_log2",
            max_deg_free = 6L,
            nonlinear_reg = nonlinear_reg,
            function_nls_preds = function_nls_preds,
            sigmoid_formula = stats::as.formula(
              "titer_increase_log2 ~ d + (a - d)/(1 + (pretiter_log2/c)^b)"
            )
          )
          
          # Save model results
          model_fit_path <- here::here(
            "results/output",
            paste0(
              model_prefix,
              "-",
              "reliability", "-",
              reliability,
              "-",
              split_group,
              ".rds.xz"
            )
          )
          
          saveRDS(
            model_fit$results,
            model_fit_path,
            compress = "xz"
          )
          
          model_fit
          
        } else {
          
          NULL
          
        }
      }
    )
  ),
  
  tarchetypes::tar_map(
    values = combined_values,
    names = reliability,
    
    targets::tar_target(
      ti_reliability,
      {
        # combine ONLY the 14 models for this reliability.
        # tar_map() substitutes model_1, ..., model_14 with the
        # appropriate target names when the pipeline is constructed.
        models <- list(
          model_1,
          model_2,
          model_3,
          model_4,
          model_5,
          model_6,
          model_7,
          model_8,
          model_9,
          model_10,
          model_11,
          model_12,
          model_13,
          model_14
        )
        
        # tar_map() substitutes reliability directly into this expression.
        model_prefix <- paste0(
          "pre-ti-reliability-",
          reliability
        )
        
        combined <- function_model_combine(
          models = models,
          model_prefix = model_prefix,
          results_dirs = results_dirs,
          sensitivity = FALSE
        )
        
        # Save combined model
        saveRDS(
          combined,
          here::here(
            "results/large-files",
            paste0(
              model_prefix,
              "-models-all.rds.xz"
            )
          ),
          compress = "xz"
        )
        
        combined
      },
      format = "rds"
    )
  ),
  targets::tar_target(
    ti_median_variance_reliability_1,
    {
      t1 <- pare_data_nested_reliability |>
        dplyr::filter(reliability == 1) |>
        dplyr::group_by(assay) |>
        dplyr::reframe(median_variance = median(variance_pretiter_log2)) |>
        dplyr::mutate(
          reliability_moderate = 1 - 0.175 / median_variance,
          reliability_strong = 1 - 0.350 / median_variance,
          dplyr::across(
            .cols = dplyr::where(is.numeric),
            .fns = \(x) round(x, 2)
          )
        )
      
      f1 <- t1 |>
        flextable::flextable() |>
        # set two-line header
        flextable::set_header_df(
          mapping = data.frame(
            col_keys = colnames(t1),
            line1 = c(rep("", 2), rep("Reliability assuming", 2)),
            line2 = colnames(t1),
            stringsAsFactors = FALSE
          ),
          key = "col_keys"
        ) |>
        flextable::merge_h(part = "header") |>
        flextable::align(align = "center", part = "header") |>
        # nicer labels
        flextable::set_header_labels(
          assay = "Assay",
          median_variance = "Median variance",
          reliability_moderate = "Moderate error (0.175)",
          reliability_strong = "Strong error (0.35)"
        ) |>
        # column widths
        flextable::theme_box() |>
        flextable::align(align = "center", part = "all")
      
      readr::write_rds(
        f1,
        here::here(
          "results/manuscript",
          paste0(
            model_prefix,
            "-table-median-variance-reliability-1.rds"
          )
        )
      )
      
      f1 # return as target value
    },
    format = "rds"
  ),
  
  
  ## collect model outputs----
  tarchetypes::tar_map(
    values = model_values,
    names = reliability,
    
    targets::tar_target(
      ti_tidy_reliability,
      {
        tidy <- function_extract_tidy(
          combined,
          results_dirs
        )
        
        readr::write_rds(
          tidy,
          here::here(
            "results/output",
            paste0(
              model_prefix,
              "-reliability-",
              reliability,
              "-models-tidy.rds"
            )
          )
        )
        
        tidy # return as target value
      },
      format = "rds"
    )
  ),
  
  ### extract cv rmse estimates ----
  tarchetypes::tar_map(
    values = model_values,
    names = reliability,
    
    targets::tar_target(
      ti_cv_rmses_reliability,
      {
        model_cv_rmses <- function_extract_cv_rmse(
          combined,
          results_dirs
        )
        
        model_cv_rmses |>
          dplyr::mutate(
            model = factor(
              model,
              labels = c("Linear" , "Sigmoid", "Natural cubic spline (DF)")
            )
          ) |> 
          readr::write_rds(
            here::here(
              "results/output",
              paste0(
                model_prefix,
                "-reliability-",
                reliability,
                "-models-cv-rmses.rds"
              )
            )
          )
        
        model_cv_rmses # return as target value
      },
      format = "rds"
    )
  ),
  
  ### cv rmse summary table ----
  # ### extract cv rmse estimates ----
  
  tarchetypes::tar_map(
    values = model_values,
    names = reliability,
    
    targets::tar_target(
      ti_cv_rmse_summary_reliability,
      {
        cv_rmse_summary <- function_csv_cv_rmse_summary(
          cv_rmses,
          results_dirs
        )
        
        readr::write_csv(
          cv_rmse_summary,
          here::here(
            "results/csv-tables",
            paste0(
              "table-",
              model_prefix,
              "-reliability-",
              reliability,
              "-cv-rmse.csv"
            )
          )
        )
        
        cv_rmse_summary # return as target value
      },
      format = "rds"
    )
  ),
  
  ### model support summary ----
  tarchetypes::tar_map(
    values = model_values,
    names = reliability,
    
    targets::tar_target(
      ti_cv_rmse_model_summary_reliability,
      {
        cv_rmse_model_summary <- function_make_cv_rmse_model_summary(
          cv_rmses,
          results_dirs
        )
        
        readr::write_rds(
          cv_rmse_model_summary,
          here::here(
            "results/output",
            paste0(
              model_prefix,
              "-reliability-",
              reliability,
              "-cv-rmse-models-summary.rds"
            )
          )
        )
        
        cv_rmse_model_summary # return as target value
      },
      format = "rds"
    )
  ),
  
  tarchetypes::tar_map(
    values = model_values,
    names = reliability,
    
    tarchetypes::tar_map(
      values = tibble::tibble(
        posterior_delta2 = c(
          "posterior_delta_cauchy"#,
          # "posterior_delta_normal",
          # "posterior_delta_gamma",
          # "posterior_delta_ss_cauchy"
        )
      ),
      names = posterior_delta2,
      
      targets::tar_target(
        ti,
        {
          model_posterior_delta <- function_extract_posterior_delta(
            combined,
            posterior_delta = posterior_delta2,
            results_dirs
          )
          
          saveRDS(
            model_posterior_delta,
            here::here(
              "results/output",
              paste0(
                model_prefix,
                "-reliability-",
                reliability,
                "-",
                posterior_delta2,
                ".rds.xz"
              )
            ),
            compress = "xz"
          )
          
          model_posterior_delta
        },
        format = "rds"
      )
    )
  ),
  
  tarchetypes::tar_map(
    values = model_values,
    names = reliability,
    
    tarchetypes::tar_map(
      values = tibble::tibble(
        rmse_posterior_summary2 = c(
          "rmse_posterior_summary_cauchy"#,
          # "rmse_posterior_summary_normal",
          # "rmse_posterior_summary_gamma",
          # "rmse_posterior_summary_ss_cauchy"
        )
      ),
      names = rmse_posterior_summary2,
      
      targets::tar_target(
        ti,
        {
          model_posterior_rmse_summary <- function_extract_posterior_rmse_summary(
            combined,
            rmse_posterior_summary = rmse_posterior_summary2,
            results_dirs
          )
          
          readr::write_rds(
            model_posterior_rmse_summary,
            here::here(
              "results/output",
              paste0(
                model_prefix,
                "-reliability-",
                reliability,
                "-",
                rmse_posterior_summary2,
                ".rds"
              )
            )
          )
          
          model_posterior_rmse_summary # return as target value
        },
        format = "rds"
      )
    )
  ),
  
  ### posterior rmse contrast summary ----
  tarchetypes::tar_map(
    values = model_values,
    names = reliability,
    
    tarchetypes::tar_map(
      values = tibble::tibble(
        posterior_delta_summary2 = c(
          "posterior_delta_summary_cauchy"#,
          # "posterior_delta_summary_normal",
          # "posterior_delta_summary_gamma",
          # "posterior_delta_summary_ss_cauchy"
        )
      ),
      names = posterior_delta_summary2,
      
      targets::tar_target(
        ti,
        {
          model_posterior_delta_summary <- function_extract_posterior_delta_summary(
            combined,
            posterior_delta_summary = posterior_delta_summary2,
            results_dirs
          )
          
          readr::write_rds(
            model_posterior_delta_summary,
            here::here(
              "results/output",
              paste0(
                model_prefix,
                "-reliability-",
                reliability,
                # "-posterior-delta-summary",
                "-",
                posterior_delta_summary2,
                ".rds"
              )
            )
          )
          
          model_posterior_delta_summary # return as target value
        },
        format = "rds"
      )
    )
  ),
  
  tarchetypes::tar_map(
    values = prior_model_values,
    names = prior_intercept_reliability,
    
    targets::tar_target(
      ti_posterior_rmse_delta_summary,
      {
        model_posterior_rmse_delta_summary <- function_posterior_rmse_delta_summary(
          posterior_rmse_summary,
          posterior_delta_summary,
          results_dirs
        )
        
        readr::write_rds(
          model_posterior_rmse_delta_summary,
          here::here(
            "results/output",
            paste0(
              model_prefix,
              "-reliability-",
              reliability,
              "-model-posterior-rmse-delta-summary",
              "-",
              prior_intercept,
              ".rds"
            )
          )
        )
        
        model_posterior_rmse_delta_summary # return as target value
      },
      format = "rds"
    )
  ),
  
  tarchetypes::tar_map(
    values = prior_model_values,
    names = prior_intercept_reliability,
    
    targets::tar_target(
      ti_posterior_rmse,
      {
        table_posterior_rmse <- function_csv_posterior_rmse(
          posterior_rmse_delta_summary,
          results_dirs
        )
        
        readr::write_csv(
          table_posterior_rmse,
          here::here(
            "results/csv-tables",
            paste0(
              "table-",
              model_prefix,
              "-reliability-",
              reliability,
              "-posterior-rmse",
              "-",
              prior_intercept,
              ".csv"
            )
          )
        )
        
        table_posterior_rmse # return as target value
      },
      format = "rds"
    )
  ),
  
  ## model support summary ----
  tarchetypes::tar_map(
    values = prior_model_values,
    names = prior_intercept_reliability,
    
    targets::tar_target(
      ti_model_summary,
      {
        model_summary <- function_make_model_summary(
          posterior_delta_summary,
          results_dirs
        )
        
        readr::write_rds(
          model_summary,
          here::here(
            "results/output",
            paste0(
              model_prefix,
              "-reliability-",
              reliability,
              "-models-summary",
              "-",
              prior_intercept,
              ".rds"
            )
          )
        )
        
        model_summary # return as target value
      },
      format = "rds"
    )
  ),
  
  # # across model comparsions ----
  # tarchetypes::tar_map(
  #   values = prior_model_values,
  #   names = prior_intercept_reliability,
  #   
  #   targets::tar_target(
  #     ti_across_assay_contrasts_table,
  #     {
  #       across_assay_contrasts_table <- function_across_assay_contrasts_tables(
  #         posterior_rmse,
  #         model_prefix
  #       )
  #       
  #       across_assay_contrasts_table # return as target value
  #     },
  #     format = "rds"
  #   )
  # ),
  # 
  # tarchetypes::tar_map(
  #   values = prior_model_values,
  #   names = prior_intercept_reliability,
  #   targets::tar_target(
  #     across_assay_contrasts_table_reliability,
  #     {
  #       files <- save_across_tables(
  #         table_posterior_rmse = across_assay_contrasts_table,
  #         tables = list(
  #           "across-contrasts" = across_assay_contrasts_table$across_contrasts,
  #           "across-assays-both" = across_assay_contrasts_table$across_assays_both,
  #           "across-assays-sigmoid" = across_assay_contrasts_table$across_assays_sigmoid,
  #           "across-assays-spline" = across_assay_contrasts_table$across_assays_spline
  #         ),
  #         model_prefix = model_prefix,
  #         out_dir = "results/manuscript",
  #         sensitivity = FALSE,
  #         reliability = reliability,
  #         prior_intercept = prior_intercept
  #       )
  #       
  #       # NULL
  #       
  #     },
  #     format = "rds"
  #   )
  # ),
  
  targets::tar_target(
    ti_manuscript_table_model_summary,
    {
      manuscript_model_summary <- function_table_model_support_all(
        ti_posterior_delta_summary_1 = ti_posterior_delta_summary_cauchy_1,
        ti_posterior_delta_summary_0.9 = ti_posterior_delta_summary_cauchy_0.9,
        ti_posterior_delta_summary_0.8 = ti_posterior_delta_summary_cauchy_0.8,
        strain_data = strain_data,
        prior_intercept = "cauchy"
      )
      
      save_model_support1(
          tables = manuscript_model_summary,
          model_prefix = "pre-ti",
          reliability = "all",
          prior_intercept = "cauchy",
          sensitivity = F
        )
      
      manuscript_model_summary # return as target value
    },
    format = "rds"
  ),
  
  targets::tar_target(
    ti_manuscript_table_median_cv_rmse_in_sample,
    {
      manuscript_median_cv_rmse_in_sample <- function_table_in_sample_metrics(
        ti_reliability_1, ti_cv_rmse_model_summary_reliability_1, strain_data
      )
      
      save_in_sample_table(
        tables = manuscript_median_cv_rmse_in_sample,
        model_prefix = "pre-ti",
        reliability = "1",
        prior_intercept = "cauchy",
        sensitivity = F
      )
      
      readr::write_csv(
        manuscript_median_cv_rmse_in_sample$"all-cv-rmse-in-sample",
        here::here("results/csv-tables/table-cv-rmse-in-sample-metrics.csv")
      )
      
      manuscript_median_cv_rmse_in_sample # return as target value
    },
    format = "rds"
  ),
  
  # plots ----
  ### model support summary ----
  tarchetypes::tar_map(
    values = model_values,
    names = reliability,
    targets::tar_target(
      ti_data_preds_reliability,
      {
        cv_nested <- cv_rmse_model_summary |>
          tidyr::nest(
            cv_rmse_model_summary = c(model, opt_deg_free, paste_cv_rmse)
          )
        
        ti_data_preds <- ti_model |>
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
    )
  ),
  
  # fitted plots ----
  # tarchetypes::tar_map(
  #   values = model_values,
  #   names = reliability,
    targets::tar_target(
      ti_fig_fitted_results_reliability_1,
      {
        
        fitted_results <- function_plot_patchwork_fitted_plots(
          data_preds = ti_data_preds_reliability_1,
          model_prefix = model_prefix,
          titer_scales = titer_scales_reliability,
          geom_text_size = 4,
          patch_title_size = 10 * 2,
          patch_caption_size = 10 * 1.3,
          reliability = reliability
        )
        
        save_patchwork_plots(fitted_results$patchwork_plots, reliability = 1)
        
        NULL # return NULL
        
      },
      
      format = "file"
    # )
  ),
  
  ### cv rmse plots ----
  # tarchetypes::tar_map(
  #   values = model_values,
  #   names = reliability,
    targets::tar_target(
      ti_fig_cv_rmse_reliability_1,
      {
        
        cv_rmse_results <- function_plot_patchwork_cv_rmse_plots(
          model_cv_rmses = function_nest_model_cv_rmses(ti_cv_rmses_reliability_1),
          model_prefix = model_prefix,
          patch_title_size = 10 * 2,
          patch_caption_size = 10 * 1.9
        )
        
        save_patchwork_plots(cv_rmse_results$patchwork_plots, reliability = 1)
        
        NULL
      },
      
      format = "file"
    # )
  ),
  
  ## model support summary ----
  tarchetypes::tar_map(
    values = model_values,
    names = reliability,
    targets::tar_target(
      ti_opt_df_reliability,
      {
        opt_df <- function_table_opt_df(
          model_summary = model_summary,
          strain_data  = strain_data,
          reliability = reliability
        )
        
        opt_df$opt_df # return as target value
        
      },
      format = "rds"
    )
  ),
  
  ### posterior delta plots ----
  # tarchetypes::tar_map(
  #   values = model_values,
  #   names = reliability,
    targets::tar_target(
      ti_fig_posterior_delta_results_reliability_1,
      {
        
        posterior_delta_results <- function_plot_patchwork_posterior_delta_plots(
          model_posterior_delta = ti_posterior_delta_cauchy_1,
          model_prefix = model_prefix,
          geom_text_size = 4,
          patch_title_size = 10 * 2,
          patch_caption_size = 10 * 1.9
        )
        
        save_patchwork_plots(posterior_delta_results$patchwork_plots, reliability = 1)
        
        NULL # return NULL
        
      },
      
      format = "file"
    # )
  ),
  
  ## selects the plots for main text/ supplement figures
  tarchetypes::tar_map(
    values = model_values,
    names = reliability,
    targets::tar_target(
      name = plot_key_reliability,
      command = function_manuscript_plot_key(
        ti_model,
        plot_order = list(
          # sigmoid HAI
          c(
            "fluvac-fl-hai-b-phuket-3073-2013-2015-16-hd-iiv",
            "uriv-hai-a-h1n1-michigan-45-2015-2017-18-sd-iiv",
            "fluvac-ga-hai-a-h1n1-michigan-45-2015-2017-18-sd-iiv"),
          
          # spline HAI
          c("ha-nam-hai-a-h3n2-hong-kong-4801-2014-2016-17-sd-iiv",
            "fluvac-ga-hai-a-h1n1-victoria-4897-2022-2023-24-c-iiv",
            "fluvac-ga-hai-b-brisbane-60-2008-2017-18-sd-iiv"),
          
          # sigmoid non-HAI
          c("uriv-elisa-a-h3n2-switzerland-9715293-2013-2018-19-c-iiv",
            "uriv-elisa-a-h1n1-california-4-2009-2018-19-hd-iiv",
            "uriv-elisa-a-h1n1-california-4-2009-2017-18-hd-iiv"),
          
          # spline non-HAI
          c("pivot-mn-a-h3n2-hong-kong-4801-2014-2017-18-a-iiv",
            "sysflu-mn-a-h1n1-brisbane-59-2007-2009-10-sd-iiv",
            "uriv-elisa-b-florida-4-2006-2017-18-c-iiv")
        )
      ),
      format = "rds"
    )
  ),
  
  tarchetypes::tar_map(
    values = model_values,
    names = reliability,
    targets::tar_target(
      ti_manuscript_fitted_figures_reliability,
      {
        
        plot_names <- purrr::map(
          plot_key$data, ~ dplyr::pull(.x, name)
        ) |>
          unlist() |>
          unique()
        
        fitted_results <- function_plot_patchwork_fitted_plots(
          data_preds = data_preds |>
            dplyr::filter(name %in% plot_names),
          model_prefix = model_prefix,
          titer_scales = titer_scales_reliability,
          reliability = reliability,
          geom_text_size = 3.235,
          patch_title_size = 5 * 1.3,
          patch_caption_size = 5 * 1.2
        )
        
        results <- fitted_results$individual_plots
        
        for (i in seq_len(nrow(plot_key))) {
          function_manuscript_fitted_figures(
            results,
            plot_key,
            i,
            model_prefix,
            base_size = 8,
            out_dir = "results/manuscript",
            reliability = reliability
          )
          
        }
        
        NULL # return NULL
        
      },
      
      format = "file" # ensures correct hashing
    )
  ),
  ### manuscript posterior delta ----
  tarchetypes::tar_map(
    values = model_values,
    names = reliability,
    targets::tar_target(
      ti_manuscript_posterior_delta_figures_reliability,
      {
        plot_names <- purrr::map(
          plot_key$data, ~ dplyr::pull(.x, name)
        ) |>
          unlist() |>
          unique()
        
        posterior_delta_results <- function_plot_patchwork_posterior_delta_plots(
          model_posterior_delta = posterior_delta |>
            dplyr::filter(name %in% plot_names),
          model_prefix = model_prefix,
          geom_text_size = 3,
          patch_title_size = 5 * 1.3,
          patch_caption_size = 5 * 1.2
        )
        
        results <- posterior_delta_results$individual_plots
        
        for (i in seq_len(nrow(plot_key))) {
          function_manuscript_posterior_delta_figures(
            results,
            plot_key,
            i,
            model_prefix,
            base_size = 8,
            out_dir = "results/manuscript",
            reliability = reliability
          )
        }
        
        NULL # return NULL
  
      },
      
      format = "file" # ensures correct hashing
    )
  ),
  
  ### spline optimal degree (supplement) ----
  targets::tar_target(
    name = ti_manuscript_spline_degs_plot,
    command = function_plot_spline_degs(
      ti_model_summary_cauchy_1,
      results_dirs,
      out_dir = "results/manuscript"
    ),
    format = "rds"
  ),
  
  ### cv rmse table (supplement)  ----
  tarchetypes::tar_map(
    values = model_values,
    names = reliability,
    targets::tar_target(
      name = ti_manuscript_cv_rmse_table_supplement,
      command = function_manuscript_cv_rmse_table(
        ti_model,
        cv_rmse_summary,
        plot_key,
        results_dirs,
        reliability = reliability,
        out_dir = "results/manuscript"
      ),
      format = "rds"
    )
  ),
  
  ###  posterior delta table(supplement) ----
  tarchetypes::tar_map(
    values = model_values,
    names = reliability,
    targets::tar_target(
      name = ti_posterior_delta_table_supplement,
      command = function_manuscript_posterior_delta_table(
        ti_model,
        posterior_rmse,
        plot_key,
        results_dirs,
        reliability = reliability,
        out_dir = "results/manuscript"
      ),
      format = "rds"
    )
  ),
  
  ### sigmoid parameters table (supplement) ----
  tarchetypes::tar_map(
    values = model_values,
    names = reliability,
    targets::tar_target(
      name = ti_manuscript_sigmoid_parameter_table,
      command = function_table_sigmoid_parameter(
        plot_key, 
        ti_tidy,
        model_summary,
        model_prefix,
        results_dirs,
        reliability = reliability,
        out_dir = "results/manuscript"
      ),
      format = "rds"
    )
  ),
  
  # remove all 'lib' directories inside "results" folder that result from taking png of html tables using webshot2
  targets::tar_target(
    cleanup_lib_dirs_main,
    {
      # perform cleanup
      function_dirs_remove_lib(
        tables = list(
          who_vaccine_reccs_table,
          ti_manuscript_table_model_summary,
          ti_manuscript_table_median_cv_rmse_in_sample
        )
      )
      
      NULL # return NULL
      
    },
    
    cue = targets::tar_cue(mode = "always")
  )
)

lod_targets <- source("_targets_sensitivity.R", local = TRUE)$value

list(main_targets, lod_targets)