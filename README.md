readme: Modeling the influence of pre-existing titers on influenza
vaccine responses across multiple human cohorts
================
2026-12-10

# About this project

All data and code necessary for reproducing the results of “Modeling the
influence of pre-existing titers on influenza vaccine responses across
multiple human cohorts” are included in the GitHub repo. This project
uses `renv` for dependency management and uses `targets` to implement
the pipeline.

# Reproducing results

## 1. Setup `renv`

First, the necessary packages must be installed from the `renv`
lockfile. To restore the project environment using the lockfile, run the
command:

``` r
renv::restore()
# renv::rebuild() # if restore fails, try rebuild
```

This installs all required packages and activates the project-specific
library.

## 2. Running the `targets` pipeline

The second step is to run the `targets` pipeline.

Run the combined workflow from the project root with:

``` r
targets::tar_make()
```

It runs the primary analysis, regression-calibration sensitivity
analyses, and LOD sensitivity analysis.

Set `run_full_analysis` in `_targets.R` to control model fitting for the
primary and regression-calibration analyses. Set `run_full_lod_analysis`
in `_targets_sensitivity.R` to control fitting for the LOD analysis. Set
either switch to `TRUE` to fit the corresponding models or `FALSE` to
reuse the precomputed model objects in results/output/. If those objects
are missing, set the corresponding switch to `TRUE`.

### Performance notes

This is a RAM and CPU intensive workflow. This analysis was run on a
MacBook Pro (Apple M3 Max chip) with a 16-core CPU and 128 GB RAM, and
took about 3 hours to run entirely. The estimated run-time will depend
on the processing power of your machine. Reproducibility tests on a
Windows 11 machine took about 1.75 hours using a Dell Precision 5820
Tower X-Series with Intel(R) Core i9-10900x CPU @ 3.70 GHz with 10 cores
and 20 threads and 64 GB RAM. The reproducibility test utilized
hyperthreads, resulting in 18 logical CPUs. All of the scripts used in
the targets pipeline are stored in the folder `R/`.

### Inspecting `targets` objects or functions

The workflow is fully automated using the `targets` framework. After
initiating the pipeline with `targets::tar_make()`, all downstream
steps– including data processing, model fitting (if applicable), and
generation of plots and tables– are executed without manual
intervention. All outputs (figures, tables, and intermediate objects)
are defined as targets and are built according to the pipeline’s
dependency graph.

Although individual analysis scripts and functions are not intended to
be executed manually, they can be run interactively by first loading the
required objects and functions into the environment.

Once one of the `_targets.R` pipelines has been executed, you can load
objects from the pipeline into your environment using targets. For
example:

``` r
targets::tar_load(pare_data)
targets::tar_load(ti_data_preds_reliability_1)
```

This loads the specified targets into the global environment, enabling
ad hoc exploration without re-running the full pipeline.

# Project structure

- All analysis code is located in the `R/` directory.
- All data files are located in the `data/` directory.
- All results are located in the `results` directory.
- The manuscript and supplemental materials are located in the
  `products/manuscript` folder.

## Data preparation

#### <a href="R/0-function-data-nest.R" target="_blank">function_data_nest</a>

- Nests data by study x assay x vaccine_type x season x strain.

#### <a href="R/0-function-data-strain.R" target="_blank">function_data_strain</a>

- Extracts all unique strains.

## Descriptive tables and summaries

#### <a href="R/4-function-manuscript-table-study-summary.R" target="_blank">function_table_study_summary</a>

- Creates a summary table of study characteristics.

#### <a href="R/4-function-manuscript-table-strains.R" target="_blank">function_table_strains</a>

- Creates a table of assay strains used across studies.

#### <a href="R/4-function-manuscript-table-who-recommendations.R" target="_blank">function_table_who_recommendation</a>

- Create a table summarizing WHO vaccine/strain recommendations.

#### <a href="R/4-function-manuscript-table-sample-pairs.R" target="_blank">function_table_sample_pairs</a>

- Creates table of pre-post sample pairs by study and assay.

#### <a href="R/3-function-csv-gmt.R" target="_blank">function_csv_gmt</a>

- Computes geometric mean titers (GMTs) makes result table.

## Model specification and fitting

#### <a href="R/1-function-model-1-set-parsnips-nls.R" target="_blank">setup_nonlinear_reg</a>

- Setups up custom parsnip model.

#### <a href="R/1-function-model-2-nls-preds.R" target="_blank">function_nls_preds</a>

- Computes predictions and 95% CI for sigmoid model.

#### <a href="R/1-function-model-3-lm-sigmoid-ncs.R" target="_blank">function_model_lm_sigmoid_ncs</a>

- Core per‑dataset fitter: prepares data, fits 3 model families (linear,
  sigmoid , natural cubic spline), collects predictions, CV RMSEs, runs
  tidyposterior resampling (posterior RMSE and contrasts) and returns a
  structured result list.

#### <a href="R/1-function-model-4-orchestrate.R" target="_blank">function_model_orchestrate</a>

- Orchestrator for model fitting function.

#### <a href="R/1-function-model-5-combine-final.R" target="_blank">function_model_combine</a>

- Compiles individual splits and stores in one object.

## Extract results

#### <a href="R/2-function-extract-cv-rmse.R" target="_blank">function_extract_cv_rmse</a>

- Extracts CV RMSEs from model results object.

#### <a href="R/3-function-make-cv-rmse-model-summary.R" target="_blank">function_make_cv_rmse_model_summary</a>

- Makes CV RMSE models summary.

#### <a href="R/2-function-extract-tidy.R" target="_blank">function_extract_tidy</a>

- Extracts model coefficients from model results object.

#### <a href="R/2-function-extract-posterior-rmse-summary.R" target="_blank">function_extract_posterior_rmse_summary</a>

- Extracts posterior rmse summary from model results object.

#### <a href="R/2-function-extract-posterior-delta.R" target="_blank">function_extract_posterior_delta</a>

- Extracts posterior delta from model results object.

#### <a href="R/2-function-extract-posterior-delta-summary.R" target="_blank">function_extract_posterior_delta_summary</a>

- Extracts posterior delta summary from model results object.

#### <a href="R/3-function-make-model-summary.R" target="_blank">function_make_model_summary</a>

- Makes model summary.

## Results tables

#### <a href="R/3-function-csv-cv-rmse-summary.R" target="_blank">function_csv_cv_rmse_summary</a>

- Summarize cross‑validation RMSE (fold-level and aggregated summaries,
  group comparisons).

#### <a href="R/3-function-csv-posterior-rmse.R" target="_blank">function_csv_posterior_rmse</a>

- Creates table of posterior RMSE results (means, credible intervals).

#### <a href="R/3-function-table-posterior-delta-summary.R" target="_blank">function_posterior_rmse_delta_summary</a>

- Creates posterior delta table.

#### <a href="R/4-function-manuscript-table-model-support-all.R" target="_blank">function_table_model_support_all</a>

- Creates model-support summary tables.

#### <a href="R/4-function-manuscript-table-sigmoid-parameter.R" target="_blank">function_table_sigmoid_parameter</a>

- Creates table of sigmoid model coefficients.

#### <a href="R/4-function-manuscript-table-spline-degs.R" target="_blank">function_table_opt_df</a>

- Summarizes the optimal spline degrees of freedom.

#### <a href="R/4-function-manuscript-median-cv-rmse-in-sample.R" target="_blank">function_table_in_sample_metrics</a>

- Prepare and saves (`save_in_sample_table()`) the in-sample performance
  summaries.

## Results figures

### Descriptive plots

#### <a href="R/3-function-plot-distribution.R" target="_blank">function_plot_distribution</a>

- Plot distributions of titers variables (boxplot/ scatter/ violin) with
  stratification helpers. Saves plots.

### Fitted vs. observed plots

#### <a href="R/3-function-plot-fitted.R" target="_blank">function_plot_fit</a>

- Constructs a ggplot combining observed data, model predictions, and
  confidence intervals, with assay-specific scaling and annotations for
  CV RMSE, sample size, and (optionally) spline degrees of freedom.

#### <a href="R/3-function-plot-fitted.R" target="_blank">function_patchwork_plot_fitted</a>

- Assembles grouped fitted plots into patchwork layouts (separately for
  spline and sigmoid comparisons), applying dynamic grid sizing and
  annotated titles/subtitles/captions.

#### <a href="R/3-function-plot-fitted.R" target="_blank">function_plot_patchwork_fitted_plots</a>

- Executes the full pipeline by generating fitted plots for each model
  type, organizing them into groups, constructing patchwork panels
  across sample size strata, and returning both individual and combined
  plot outputs.

### CV RMSE plots

#### <a href="R/3-function-plot-cv-rmse.R" target="_blank">function_nest_model_cv_rmses</a>

- Groups CV RMSE results by study and experimental factors, nests them
  into list-columns, standardizes identifiers, and propagates grouping
  metadata back into each nested dataset.

#### <a href="R/3-function-plot-cv-rmse.R" target="_blank">function_plot_cv_rmse</a>

- Generates a ggplot of cross-validated RMSE values with confidence
  intervals, comparing models and highlighting optimal tuning via
  aesthetics and constrained x-axis scaling.

#### <a href="R/3-function-plot-cv-rmse.R" target="_blank">function_patchwork_plot_cv_rmse</a>

- Aggregates individual RMSE plots into dynamically sized patchwork
  layouts with shared guides and annotated titles based on grouping
  structure.

#### <a href="R/3-function-plot-cv-rmse.R" target="_blank">function_plot_patchwork_cv_rmse_plots</a>

- Orchestrates the full pipeline by creating individual RMSE plots,
  grouping them, assembling patchwork panels across sample size strata,
  and returning both individual and combined outputs.

### Posterior delta plots

#### <a href="R/3-function-plot-posterior-delta.R" target="_blank">function_normalize_posterior_delta_data</a>

- Standardizes posterior delta inputs by coercing various
  list/data-frame structures into a single tidy tibble format.

#### <a href="R/3-function-plot-posterior-delta.R" target="_blank">function_mark_empty_posterior_plot</a>

- Tags a ggplot object with a custom class to explicitly mark it as
  representing empty posterior data.

#### <a href="R/3-function-plot-posterior-delta.R" target="_blank">function_is_empty_posterior_plot</a>

- Identifies whether a plot has been flagged as an empty posterior delta
  plot via class inheritance.

#### <a href="R/3-function-plot-posterior-delta.R" target="_blank">function_plot_posterior_delta</a>

- Cleans and harmonizes posterior delta data, constructs histogram-based
  comparison plots for model contrasts (sigmoid vs linear and spline vs
  linear), and handles missing data by generating placeholder plots.

#### <a href="R/3-function-plot-posterior-delta.R" target="_blank">function_plot_patchwork_posterior_delta</a>

- Combines posterior delta plots into patchwork layouts after filtering
  out empty plots and applies group-level annotations.

#### <a href="R/3-function-plot-posterior-delta.R" target="_blank">function_plot_patchwork_posterior_delta_plots</a>

- Executes the full workflow by generating posterior delta plots per
  unit, organizing them into groups, assembling patchwork panels across
  sample size strata, and returning both individual and combined
  outputs.

#### <a href="R/4-function-manuscript-plot-spline-degs.R" target="_blank">function_plot_spline_degs</a>

- Filters and processes spline model summaries to visualize optimal
  degrees of freedom by study, assay, and vaccine type, producing and
  saving separate boxplot-based figures for HAI and non-HAI assays.

### Manuscript/supplemental figures and tables

#### <a href="R/4-function-manuscript-plot-concept-pare.R" target="_blank">function_plot_concept_figures</a>

- Creates concept figures of PARE shape and impact of varying sigmoid
  parameters used in the manuscript/ supplement.

#### <a href="R/4-function-manuscript-plot-key.R" target="_blank">function_manuscript_plot_key</a>

- Names and indices of plots used in manuscript/ supplement.

#### <a href="R/4-function-manuscript-fit-flextable-to-page.R" target="_blank">function_manuscript_fit_flextable_to_page</a>

- Fits flextable to width of docx.

#### <a href="R/4-function-manuscript-plot-fitted.R" target="_blank">function_manuscript_fitted_figures</a>

- Generates subset of fitted plots used in manuscript.

#### <a href="R/4-function-manuscript-plot-posterior-delta.R" target="_blank">function_manuscript_posterior_delta_figures</a>

- Generates subset of posterior delta plots used in manuscript.

#### <a href="R/4-function-manuscript-table-cv-rmse.R" target="_blank">function_manuscript_cv_rmse_table</a>

- Generates CV RMSE table for subset of models used in manuscript.

#### <a href="R/4-function-manuscript-table-posterior-delta.R" target="_blank">function_manuscript_posterior_delta_table</a>

- Generates posterior delta table for subset of models used in
  manuscript.

## Utilities/ helpers

#### <a href="R/0-function-dirs-create-results.R" target="_blank">function_dirs_create_results</a>

- Creates/ checks that results folders and subfolders exist

#### <a href="R/5-function-dirs-remove-lib.R" target="_blank">function_dirs_remove_lib</a>

- Removes empty `lib` directories made from taking screenshots of HTML
  tables.

#### <a href="R/0-function-plot-helpers-theme-ms.R" target="_blank">theme_ms</a>

- Creates ggplot theme for manuscript figures (fonts, sizes, axis/text
  defaults, color palettes). Returns a theme object.

#### <a href="R/3-function-plot-helpers-titer-scales.R" target="_blank">function_plot_titer_scales</a>

- Computes axis scales by assay.

#### <a href="R/3-function-plot-helpers-patchwork.R" target="_blank">function_add_plot_ids</a>

- Standardizes plot identifiers (name) and a cleaned study label
  (study2), ensuring consistent formatting and prefixing with the
  specified model.

#### <a href="R/3-function-plot-helpers-patchwork.R" target="_blank">function_prepare_plot_groups</a>

- Organizes results into grouped subsets based on sample size (tot_n)
  and study characteristics, while modifying plot objects to remove
  redundant y-axes for layout consistency

#### <a href="R/3-function-plot-helpers-patchwork.R" target="_blank">save_patchwork_plots</a>

- Iterates over grouped plot data to dynamically compute dimensions,
  construct file paths, and save patchwork plots to disk with structured
  naming and directory organization.

#### <a href="R/3-function-plot-helpers-patchwork.R" target="_blank">add_tag</a>

- Annotates a ggplot object with a prominent label tag placed in the
  top-left corner using layered text rendering for visibility.
