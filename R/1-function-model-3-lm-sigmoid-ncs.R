# about this function ----
# This function carries out all the model fitting, collects CV RMSE metrics, and performs the Bayesian resamping analysis and assembles the results in a list. This function also uses two other functions: `nonlinear_reg()`, and `function_nls_preds()`
# 
# `nonlinear_reg()`: Sets up the a new parsnips model for fitting nls models. The path is "R/0-set-parsnips-nls.R".
# 
# `function_nls_preds()`: Predictions model fitted line and confidence intervals for the four-parameter logistic model. The path is "R/1-function-model-nls-preds.R"

library(splines2) # necessary for recipes::step_spline_natural()

function_model_lm_sigmoid_ncs <- function(data,  x_var, y_var, max_deg_free, nonlinear_reg, function_nls_preds, sigmoid_formula) {
  
  #-----------------------------------#
  # DATA PREPARATION ----
  #-----------------------------------#
  
  ## subset data ----
  
  data <- data |>
    # select only necessary columns
    dplyr::select(
      study,
      season_subject_id,
      season,
      subtype_season,
      subtype,
      strain,
      # strain_short,
      vaccine,
      vaccine_type,
      # vaccine_route,
      assay,
      pretiter_log2,
      posttiter_log2,
      titer_increase_log2
    ) |> 
    # add row_id for merging predictions with original predictor values later (same format used in tidymodels)
    dplyr::mutate(
      .row = dplyr::row_number()
    )
  
  ## make id labels ----
  # function to pull id label
  pull_id <- function(var) {
    if (!var %in% colnames(data)) {
      stop(paste0("Column '", var, "' not found in data"))
    }
    vals <- data[[var]] |> unique() |> as.character()
    if (length(vals) == 0) {
      stop(paste0("Column '", var, "' is empty"))
    }
    return(vals)
  }
  
  # assign id labels
  study_id <- pull_id("study")
  assay_id <- pull_id("assay")
  season_id <- pull_id("season")
  subtype_season_id <- pull_id("subtype_season")
  subtype_id <- pull_id("subtype")
  strain_id <- pull_id("strain")
  # strain_short_id <- pull_id("strain_short")
  vaccine_id <- pull_id("vaccine_type")
  
  # build path components
  components <- if (length(vaccine_id) > 1) {
    c(study_id, assay_id, strain_id, season_id)
  } else {
    c(study_id,
      assay_id,
      strain_id,
      season_id,
      vaccine_id)
  }
  
  # collapse into path and clean
  path <- components |> 
    paste(collapse = "-") |>
    stringr::str_to_lower() |> 
    stringr::str_replace_all(" \\(", "-") |> 
    stringr::str_replace_all("\\)", "-") |> 
    stringr::str_replace_all("/", "-") |> 
    stringr::str_replace_all(" ", "-") |> 
    stringr::str_replace_all("à", "a")
  
  # make tibble of meta data 
  meta_data <- tibble::tibble(
    path = path,
    study = study_id,
    assay = assay_id,
    subtype = subtype_id,
    strain = strain_id,
    # strain_short = strain_short_id,
    vaccine_type = vaccine_id,
    season = season_id,
    subtype_season = subtype_season_id
  )
  
  #-----------------------------------#
  # MODEL SETUP ----
  #-----------------------------------#
  
  ## set seed for reproducibility ----
  set.seed(123)
  
  ## create resamples ----
  # 5 fold with 20 repeats (100 resamples total)
  dat_folds <- rsample::vfold_cv(data,  v = 5, repeats = 20)
  
  ## linear regression model specification ----
  lm_spec <- parsnip::linear_reg() |>
    parsnip::set_engine("lm") |>
    parsnip::set_mode("regression")
  
  ## control grid specs ----
  tidy_ctrl <- tune::control_grid(
    save_pred = TRUE,
    save_workflow = TRUE,
  )
  
  ## model recipes (lm and spline) ----
  
  ### lm model recipe -----
  recipe_lm <- recipes::recipe(
    as.formula(paste(y_var, "~", x_var)),
    data = data
  )
  
  ### spline model recipe -----
  recipe_spline <- recipe_lm |>
    recipes::step_spline_natural(
      !!rlang::sym(x_var),
      deg_free = tune::tune("spline_df"),
      complete_set = FALSE # excluded the first basis from the output (intercept = FALSE); if TRUE, an intercept is included in the basis
    )
  
  ### list of model recipes -----
  recipes_list <- list(
    lm = recipe_lm,
    spline = recipe_spline
  )
  
  ## making tuning grid for degree of freedom for splines ----
  tuning_grid <- recipe_spline |>
    hardhat::extract_parameter_set_dials() |>
    recipes::update(
      spline_df = dials::degree_int(range = c(2L, max_deg_free))
    ) |>
    dials::grid_regular(
      levels = c(spline_df = max_deg_free)
    )
  
  ## sigmoid model starting parameters ----
  ## use linear model to get estimates for starting parameters
  lm_fit <- stats::lm(
    formula = stats::as.formula(paste(y_var, "~", x_var)),
    data = data
  )
  
  ## pull parameter estimates
  slope <- stats::coef(lm_fit)[2] |> as.numeric() 
  
  # get minimum and maximum observed x
  x_min <- min(data[[x_var]], na.rm = TRUE)
  x_max <- max(data[[x_var]], na.rm = TRUE)
  
  # get sign of slope: +1 for positive, -1 for negative, 0 if exactly zero
  slope_sign <- base::sign(slope)
  
  # predict corresponding y values at min/max x
  y_pred <- lm_fit |> 
    stats::predict(
      newdata = tibble::tibble(!!x_var := c(x_min, x_max))
    )
  
  # combine into a tibble
  starting_results <- tibble::tibble(
    x = c(x_min, x_max),
    y_hat = y_pred
  )
  
  ### a parameter ----
  # a is the theoretical response as pre-titer (log2) approaches 0
  # constrained a upper limit to be 0.1 or larger (later steps)
  ## a1 be used to make the starting parameter and upper and lower bounds for a after sorting (later steps)
  a1 <- starting_results |> 
    dplyr::filter(x == min(x)) |>
    dplyr::pull(y_hat) |> 
    as.numeric()
  
  ### d parameter ----
  # d is the theoretical response as pre-titer (log2) approaches infinity
  #  constrained d upper limit to be 0 or larger (later steps)
  
  ## d1 will be used to make the starting parameter and upper and lower bounds for d after sorting (later steps)
  
  d1 <- starting_results |>
    dplyr::filter(x == max(x)) |>
    dplyr::pull(y_hat) |>
    as.numeric()
  
  ### c parameter----
  # value of x where y is half of a+d, mid point
  # constrain c to be 1 or larger
  ## c1 will be used to make the starting parameter and upper/lower bounds for c after sorting (later steps)
  midpoint_response <- (a1 + d1) / 2
  c1 <- data |>
    # dplyr::mutate(diff = abs(!!rlang::sym(y_var) - (a1 / 2))) |>
    dplyr::mutate(diff = abs(!!rlang::sym(y_var) - midpoint_response)) |>
    dplyr::filter(diff == min(diff, na.rm = TRUE)) |>
    dplyr::pull(!!rlang::sym(x_var)) |>
    median() |>
    max(1) # uses the larger value of median x at midpoint or 1
  
  #### assign sigmoid starting parameters and lower/ upper bounds ----
  ## sort values min to max for each parameter ----
  function_sort_params <- function(min_val, start_val, max_val, param_name) {
    sorted_vals <- sort(c(min_val, start_val, max_val))
    stats::setNames(sorted_vals, c("lwr", "init", "upr")) |> 
      tibble::as_tibble_row() |>
      dplyr::mutate(param = param_name, .before = 1)
  }
  
  # assign a starting parameters and upper/lower bounds (note that upper limit must be larger than 0.1)
  a_params <- function_sort_params(a1, a1 * 2, a1 / 2, "a") |> 
    dplyr::mutate(upr = max(upr, 0.1)) # the upr limit should be 0.1 or larger 
  
  # assign c starting parameters and upper/lower bounds
  c_params <- function_sort_params(c1, c1 * 3, c1 / 3, "c") 
  
  # assign d starting parameters and upper/lower bounds (note that upper limit must be larger than 0.01)
  d_params <- function_sort_params(d1, d1 * 2, d1 / 2, "d") |> 
    dplyr::mutate(upr = max(upr, 0)) # the upr limit should be 0 or larger 
  
  ### b parameter----
  # the slope parameter; controls the steepness around the midpoint c
  # does check on slope_sign to make sure that the curve is going in the expected direction
  
  ## next steps b1, b2, b3
  ## these will be used to make the starting parameter and upper/lower bounds for b after sorting (later steps)
  
  if ((a_params$init <= d_params$init & slope_sign == -1) | (a_params$init >= d_params$init & slope_sign == 1)) {
    ## a < d, b < 0 -> decreasing
    ## a > d, b < 0 -> increasing
    b1 <- -13
    b2 <- -0.01
  } else if ((a_params$init >= d_params$init & slope_sign == -1) | (a_params$init <= d_params$init & slope_sign == 1)) {
    ##  a > d & b > 0 -> decreasing
    ## a < d & b > 0 -> increasing
    b1 <- 0.01
    b2 <- 13
  } 
  
  b3 <- (b1 + b2) / 2 # compute mean 
  
  # assign b starting parameters and upper/lower bounds
  b_params <- function_sort_params(b1, b2, b3, "b")
  
  ## set starting parameters ----
  lwr_init_nls <- c(a = a_params$lwr, b = b_params$lwr, c = c_params$lwr, d = d_params$lwr)
  init_nls <- c(a = a_params$init, b = b_params$init, c = c_params$init, d = d_params$init)
  upr_init_nls <- c(a = a_params$upr, b = b_params$upr, c = c_params$upr, d = d_params$upr)
  
  ## sigmoid model specifications ----
  nls_spec <- nonlinear_reg() |> 
    parsnip::set_engine(
      engine = "nls",
      start = init_nls, # starting parameters
      algorithm = "port",
      upper = upr_init_nls, # upper bound
      lower = lwr_init_nls, # lower bound
      control = c(maxiter = 350, warnOnly = TRUE) # warnOnly returns last fit estimates for models that failed to converge
    ) |>
    parsnip::set_mode("regression")
  
  #-----------------------------------#
  # MODEL FITTING ----
  #-----------------------------------#
  
  ## sigmoid model workflow ----
  wflow_sigmoid <- workflows::workflow() |>
    workflows::add_recipe(recipe_lm) |>
    workflows::add_model(
      nls_spec,
      formula = sigmoid_formula # nonlinear model formula
    )
  
  ##  check that sigmoid model runs ----
  # # if fails, re-fit using the last estimates as the new starting parameters.
  # return sigmoid workflow
  check_sigmoid_fit <- tryCatch({
    
    warn_msg <- NULL
    
    # capture warnings as messages
    sig_fit <- withCallingHandlers(
      expr = {
        wflow_sigmoid |>
          infer::fit(data)
      },
      warning = function(w) {
        warn_msg <<- conditionMessage(w)
        invokeRestart("muffleWarning")
      }
    )
    
    # if warning occurs, extract last coefficients for possible restart
    if (!is.null(warn_msg)) {
      message("Sigmoid model produced warning: ", warn_msg)
      
      # extract the last estimates from the fit (if available)
      if (inherits(sig_fit, "try-error") == FALSE) {
        last_nls <- stats::coef(workflows::extract_fit_parsnip(sig_fit)$fit)
        message("Re-fitting with last estimates as new starts...")
        
        # refit using same spec, but update starting values
        nls_spec2 <- nonlinear_reg() |> 
          parsnip::set_engine(
            engine = "nls",
            start = last_nls, # use last fit starting values
            algorithm = "port",
            upper = upr_init_nls,
            lower = lwr_init_nls,
            control = c(maxiter = 350)
          ) |>
          parsnip::set_mode("regression")
        
        wflow_sigmoid <- workflows::workflow() |>
          workflows::add_recipe(recipe_lm) |>
          workflows::add_model(
            nls_spec2, # add new nls spec
            formula = sigmoid_formula # nonlinear model formula
          )
        
        # second attempt at fitting
        sig_fit2 <- tryCatch({
          wflow_sigmoid |>
            infer::fit(data)
        }, error = function(e2) {
          message("Second sigmoid model fit failed: ", e2$message)
          NULL
        })
        
        # if second fit fails, force last_nls$d = 0
        if (is.null(sig_fit2)) {
          message("Replacing last_nls$d with 0 due to repeated fit failure...")
          last_nls[["d"]] <- 0
          
          nls_spec2 <- nonlinear_reg() |> 
            parsnip::set_engine(
              engine = "nls",
              start = last_nls, # use last fit starting values
              algorithm = "port",
              upper = upr_init_nls,
              lower = lwr_init_nls,
              control = c(maxiter = 350)
            ) |>
            parsnip::set_mode("regression")
          
          wflow_sigmoid <- workflows::workflow() |>
            workflows::add_recipe(recipe_lm) |>
            workflows::add_model(
              nls_spec2, # add new nls spec
              formula = sigmoid_formula # nonlinear model formula
            )
          
        } else {
          sig_fit <- sig_fit2
        }
      }
    }
    
    wflow_sigmoid |>
      infer::fit(data)
    
  }, error = function(e) {
    message("Sigmoid model fit failed completely: ", e$message)
    NULL
  })
  
  
  ## make full workflow model set ----
  wmodel_set <- workflowsets::workflow_set(
    recipes_list,
    model = list(lm = lm_spec),
    cross = FALSE
  ) |>
    dplyr::full_join(
      workflowsets::as_workflow_set(sigmoid_nls = wflow_sigmoid),
      by = dplyr::join_by(wflow_id, info, option, result)
    )
  
  set.seed(123)
  
  ## run workflowset ----
  model_set <- wmodel_set |> 
    workflowsets::workflow_map(
      "tune_grid",
      # options for workflow_map() 
      seed = 123, 
      verbose = FALSE, 
      # options for tuning_grid() 
      grid = tuning_grid, 
      resamples = dat_folds, 
      control = tidy_ctrl, 
      metrics = yardstick::metric_set(yardstick::rmse)
    )
  
  # fit linear model ----
  fitted_lm <- model_set |>
    workflowsets::extract_workflow("lm_lm") |>
    infer::fit(data)
  
  ## fit sigmoid model----
  fitted_sigmoid <- tryCatch({
    model_set |>
      workflowsets::extract_workflow("sigmoid_nls") |>
      infer::fit(data)
  }, error = function(e) {
    message("Sigmoid model fit failed: ", e$message)
    NULL # return NULL if fitting fails
  })
  
  ## get best spline by lowest rmse ----
  # this is the degree of freedom for the `optimal` spline model
  best_deg_free <- model_set |>
    workflowsets::extract_workflow_set_result("spline_lm") |>
    tune::select_best(metric = "rmse")
  
  ## best by one standard error of lowest rmse ----
  ## we haven't used best_1se_deg_free yet, but still report
  best_1se_deg_free <- model_set |>
    workflowsets::extract_workflow_set_result("spline_lm") |>
    tune::select_by_one_std_err(... = "spline_df", metric = "rmse")
  
  ## fit natural cubic spline model with best_deg_free----
  wflow_best_spline <- model_set |>
    workflowsets::extract_workflow("spline_lm") |>
    tune::finalize_workflow(best_deg_free)
  
  fitted_best_spline <- wflow_best_spline |>
    infer::fit(data)
  
  # pull value of best_deg_free ----
  spline_df <- best_deg_free |>
    dplyr::pull(spline_df)
  
  # Calculate adjusted R-squared using tidy evaluation
  adjusted_r2 <- function(data, truth, estimate, model) {
    
    # Extract observed and predicted values
    y <- dplyr::pull(data, {{ truth }})
    y_hat <- dplyr::pull(data, {{ estimate }})
    
    # Remove incomplete observations
    valid <- stats::complete.cases(y, y_hat)
    y <- y[valid]
    y_hat <- y_hat[valid]
    
    n <- length(y)
    
    # Calculate R-squared
    r2 <- yardstick::rsq_vec(
      truth = y,
      estimate = y_hat
    )
    
    # Extract underlying fitted model
    model <- workflows::extract_fit_engine(model)
    
    resid_df <- stats::df.residual(model)
    
    # Calculate adjusted R-squared
    adj_r2 <- 1 - (1 - r2) * ((n - 1) / resid_df)
    
    return(adj_r2)
    
  }                   
  
  # in-sample statistics
  in_sample_gof <- tibble::tibble(
    # rmse
    rmse_lm = fitted_lm |>
      predict(new_data = data) |>
      dplyr::bind_cols(data) |>
      yardstick::rmse(truth = y_var, estimate = .pred) |>
      dplyr::pull(.estimate),
    rmse_sigmoid = tryCatch({
      fitted_sigmoid |>
        predict(new_data = data) |>
        dplyr::bind_cols(data) |>
        yardstick::rmse(truth = y_var, estimate = .pred) |>
        dplyr::pull(.estimate)
    }, error = function(e) NA_real_),
    rmse_spline = fitted_best_spline |>
      predict(new_data = data) |>
      dplyr::bind_cols(data) |>
      yardstick::rmse(truth = y_var, estimate = .pred) |>
      dplyr::pull(.estimate),
    
    # mae
    mae_lm = fitted_lm |>
      predict(new_data = data) |>
      dplyr::bind_cols(data) |>
      yardstick::mae(truth = y_var, estimate = .pred) |>
      dplyr::pull(.estimate),
    mae_sigmoid = tryCatch({
      fitted_sigmoid |>
        predict(new_data = data) |>
        dplyr::bind_cols(data) |>
        yardstick::mae(truth = y_var, estimate = .pred) |>
        dplyr::pull(.estimate)
    }, error = function(e) NA_real_),
    mae_spline = fitted_best_spline |>
      predict(new_data = data) |>
      dplyr::bind_cols(data) |>
      yardstick::mae(truth = y_var, estimate = .pred) |>
      dplyr::pull(.estimate),
    
    # R-squared
    rsq_lm = fitted_lm |>
      predict(new_data = data) |>
      dplyr::bind_cols(data) |>
      yardstick::rsq(truth = y_var, estimate = .pred) |>
      dplyr::pull(.estimate),
    
    rsq_sigmoid = tryCatch({
      fitted_sigmoid |>
        predict(new_data = data) |>
        dplyr::bind_cols(data) |>
        yardstick::rsq(truth = y_var, estimate = .pred) |>
        dplyr::pull(.estimate)
    }, error = function(e) NA_real_),
    
    rsq_spline = fitted_best_spline |>
      predict(new_data = data) |>
      dplyr::bind_cols(data) |>
      yardstick::rsq(truth = y_var, estimate = .pred) |>
      dplyr::pull(.estimate),
    
    # adjusted R2
    rsq_adj_lm = fitted_lm |>
      predict(new_data = data) |>
      dplyr::bind_cols(data) |>
      dplyr::summarise(
        .estimate = adjusted_r2(
          data = dplyr::pick(dplyr::everything()),
          truth = y_var,
          estimate = .pred,
          model = fitted_lm
        )
      ) |>
      dplyr::pull(.estimate),
    
    rsq_adj_sigmoid =  tryCatch({
      fitted_sigmoid |>
        predict(new_data = data) |>
        dplyr::bind_cols(data) |>
        dplyr::summarise(
          .estimate = adjusted_r2(
            data = dplyr::pick(dplyr::everything()),
            truth = y_var,
            estimate = .pred,
            model = fitted_sigmoid
          )
        ) |>
        dplyr::pull(.estimate)
    }, error = function(e) NA_real_),
    
    rsq_adj_spline = fitted_best_spline |>
      predict(new_data = data) |>
      dplyr::bind_cols(data) |>
      dplyr::summarise(
        .estimate = adjusted_r2(
          data = dplyr::pick(dplyr::everything()),
          truth = y_var,
          estimate = .pred,
          model = fitted_best_spline
        )
      ) |>
      dplyr::pull(.estimate)
  )

  #-----------------------------------#
  # PREDICTIONS ----
  #-----------------------------------#
  ## get predictions ----
  
  # make range of x values; limit to range of observed data, but start at 0.01 based on 
  # create a sequence over the observed range of the chosen x variable
  new_x <- tibble::tibble(
    !!rlang::sym(x_var) :=
      seq(
        from = max(0.01, min(data[[x_var]], na.rm = TRUE)),
        to = max(data[[x_var]], na.rm = TRUE),
        length.out = 100
      )
  )
  
  ### linear model predictions ----
  lm_preds <- stats::predict(
    object = workflows::extract_fit_parsnip(fitted_lm)$fit,
    newdata = new_x,
    interval = "confidence",
    level = 0.95,
    se.fit = TRUE
  ) |>
    (\(preds) {
      dplyr::bind_cols(
        new_x,
        tibble::as_tibble(preds$fit),
        std_error = preds$se.fit
      )
    })() |>
    dplyr::mutate(
      model = "Linear",
      .before = 1
    )
  
  ### sigmoid model predictons ----
  # use custom function to make get fitted line 95% CI for sigmoid model
  sigmoid_preds <- if (!is.null(fitted_sigmoid)) {
    function_nls_preds(
      fit = workflows::extract_fit_parsnip(fitted_sigmoid)$fit,
      new_data = new_x,
      sigmoid_formula = sigmoid_formula
    )
  } else {
    tibble::tibble(model = "Sigmoid")
  }
  
  ### spline model predictions ----
  # make recipe for the spline model with the optimal deg_free
  recipe_best_spline <- recipe_lm |>
    recipes::step_spline_natural(
      !!rlang::sym(x_var),
      deg_free = spline_df,
      complete_set = FALSE
    )
  
  spline_preds <- stats::predict(
    object = workflows::extract_fit_parsnip(fitted_best_spline)$fit,
    newdata = recipes::bake(recipes::prep(recipe_best_spline), new_data = new_x),
    interval = "confidence",
    level = 0.95,
    se.fit = TRUE
  ) |>
    # function to pull fit and se from list and bind with x values
    (\(preds) {
      dplyr::bind_cols(
        new_x,
        tibble::as_tibble(preds$fit),
        std_error = preds$se.fit
      )
    })() |>
    # add model and the degree of freedom of the spline
    dplyr::mutate(
      model = "Natural cubic spline",
      opt_deg_free = spline_df,
      .before = 1
    )
  
  # bind predictions from all models
  preds <- dplyr::bind_rows(
    lm_preds,
    sigmoid_preds,
    spline_preds
  ) 
  
  #-----------------------------------#
  # GET CV RMSEs ----
  #-----------------------------------#
  
  # remove any models with NULL metrics
  model_set_clean <- model_set |>
    dplyr::filter(
      purrr::map_lgl(result, function(res) {
        # try extracting metrics; return FALSE if NULL or missing
        metrics <- tryCatch({
          tune::collect_metrics(res, summarize = FALSE)
        }, error = function(e) NULL)
        
        !is.null(metrics) && nrow(metrics) > 0
      })
    )
  
  # get levels for splines
  splines_levels <- paste0("spline_lm", 2:max_deg_free)
  
  ## cv rmses ----
  rmse_cv <- model_set_clean |>
    # summarize RMSE across folds
    tune::collect_metrics(summarize = TRUE) |>
    dplyr::filter(.metric == "rmse") |>
    # select only relevant columns
    dplyr::select(wflow_id, .config, .metric, mean, std_err, n) |>
    # create/edit variables for wflow_id
    dplyr::mutate(
      wflow_id2 = factor(wflow_id, levels = c("lm_lm", "sigmoid_nls", "spline_lm")),
      wflow_id = factor(
        dplyr::if_else(
          stringr::str_detect(wflow_id, "spline"),
          paste0(wflow_id, as.numeric(stringr::str_extract(.config, "\\d+")) + 1),
          wflow_id
        ), levels = c("lm_lm", "sigmoid_nls", splines_levels)
      )
    )
  
  ## cv rmses by fold ----
  rmse_fold_est <- model_set_clean |>
    # do not summarize RMSE across folds
    tune::collect_metrics(summarize = FALSE) |>
    dplyr::filter(.metric == "rmse") |>
    # select only relevant columns
    dplyr::select(wflow_id, .config, id, id2 , .metric, .estimate) |>
    # create/edit variables for wflow_id
    dplyr::mutate(
      wflow_id2 = factor(wflow_id, levels = c("lm_lm", "sigmoid_nls", "spline_lm")),
      wflow_id = factor(
        dplyr::if_else(
          stringr::str_detect(wflow_id, "spline"),
          paste0(wflow_id, as.numeric(stringr::str_extract(.config, "\\d+")) + 1),
          wflow_id
        ), levels = c("lm_lm", "sigmoid_nls", splines_levels)
      )) |>
    # compute the cv rmse, number of resamples and standard error by fold
    dplyr::group_by(wflow_id, id2) |>
    dplyr::reframe(
      mean = mean(.estimate, na.rm = TRUE),
      n = sum(!is.na(.estimate)),
      std_err = sd(.estimate, na.rm = TRUE) / sqrt(n)
    )
  
  #-----------------------------------#
  # CLEAN MODEL SET FOR RESAMPLING ANALYSIS ----
  #-----------------------------------#
  
  # extract workflow set for lm ----
  lm_lm <- model_set |>
    workflowsets::extract_workflow_set_result("lm_lm")
  
  # extract workflow set for sigmoid ----
  sigmoid_nls <- model_set |>
    workflowsets::extract_workflow_set_result("sigmoid_nls")
  
  # extract workflow sets for splines ----
  spline_final_workflow <- model_set |>
    workflowsets::extract_workflow_set_result("spline_lm") |>
    tune::extract_workflow() |>
    tune::finalize_workflow(best_deg_free)
  
  spline_lm_final <- spline_final_workflow |>
    tune::fit_resamples(
      resamples = dat_folds,
      metrics = yardstick::metric_set(yardstick::rmse),
      control = tune::control_resamples(save_pred = TRUE, save_workflow = TRUE)
    )
  
  # store lm and best_deg_free spline as a workflow_set ----
  lm_best_spline_rset <- workflowsets::as_workflow_set(
    lm_lm = lm_lm,
    spline_lm = spline_lm_final,
    sigmoid_nls = sigmoid_nls,
  ) |>
    dplyr::filter(
      purrr::map_lgl(result, function(res) {
        # try extracting metrics; return FALSE if NULL or missing
        metrics <- tryCatch({
          tune::collect_metrics(res, summarize = FALSE)
        }, error = function(e) NULL)
        
        !is.null(metrics) && nrow(metrics) > 0
      })
    )
  
  #-----------------------------------#
  # BAYESIAN RESAMPLING ANALYSIS SETUP ----
  #-----------------------------------#
  set.seed(123)
  
  ## rmse anova ----
  rmse_anova_cauchy <- tidyposterior::perf_mod(
    lm_best_spline_rset,
    metric = "rmse",
    prior_intercept = rstanarm::student_t(df = 1),
    chains = 4,
    iter = 5000,
    seed = 123,
    refresh = 0
  )
  
  # rmse_anova_normal <- tidyposterior::perf_mod(
  #   lm_best_spline_rset,
  #   metric = "rmse",
  #   prior_intercept = rstanarm::normal(
  #     location = 2,
  #     scale = 1 / 1.96 # 95% of the probability lies between 1 and 3
  #   ),
  #   chains = 4,
  #   iter = 5000,
  #   seed = 123,
  #   refresh = 0
  # )
  
  # rmse_anova_gamma <- tidyposterior::perf_mod(
  #   lm_best_spline_rset,
  #   metric = "rmse",
  #   prior_intercept = rstanarm::normal(
  #     location = 2,
  #     scale = 1 / 1.96
  #   ),
  #   family = "Gamma",
  #   chains = 4,
  #   iter = 5000,
  #   seed = 123,
  #   refresh = 0
  # )
  
  # rmse_anova_ss_cauchy <- tidyposterior::perf_mod(
  #   lm_best_spline_rset,
  #   metric = "rmse",
  #   prior_intercept = rstanarm::student_t(
  #     df = 1, 
  #     location = 1,
  #     scale = 2 # 50% of the probability lies between -1 and 3),
  #   ), # scaled and shifted Cauchy
  #   chains = 4,
  #   iter = 5000,
  #   seed = 123,
  #   refresh = 0
  # )
  
  #-----------------------------------#
  # MCMC SAMPLING DIAGNOSTICS ----
  #-----------------------------------#
  
  # extract the underlying rstanarm fit
  stan_fit_cauchy <- rmse_anova_cauchy$stan
  # stan_fit_normal <- rmse_anova_normal$stan
  # stan_fit_gamma <- rmse_anova_gamma$stan
  # stan_fit_ss_cauchy <- rmse_anova_ss_cauchy$stan
  
  if (inherits(stan_fit_cauchy, "stanreg")) {
    
    # check R-hat, effective sample sizes, and parameter summaries
    mcmc_summary_cauchy <- base::summary(stan_fit_cauchy, prob = 0.95) |>
      base::as.data.frame() |>
      tibble::rownames_to_column(var = "parameter") |> 
      dplyr::mutate(prior_intercept = "Cauchy")
    
    # mcmc_summary_normal <- base::summary(stan_fit_normal) |>
    #   base::as.data.frame() |>
    #   tibble::rownames_to_column(var = "parameter") |> 
    #   dplyr::mutate(prior_intercept = "Normal")
    
    # mcmc_summary_gamma <- base::summary(stan_fit_gamma) |>
    #   base::as.data.frame() |>
    #   tibble::rownames_to_column(var = "parameter") |> 
    #   dplyr::mutate(prior_intercept = "Gamma")
    
    # mcmc_summary_ss_cauchy <- base::summary(stan_fit_ss_cauchy) |>
    #   base::as.data.frame() |>
    #   tibble::rownames_to_column(var = "parameter") |> 
    #   dplyr::mutate(prior_intercept = "Scaled and shifted Cauchy")
    
    mcmc_summary <- list(
      mcmc_summary_cauchy#, 
      # mcmc_summary_normal,
      # mcmc_summary_gamma, 
      # mcmc_summary_ss_cauchy
      
    ) |> 
      purrr::reduce(dplyr::full_join)  |>
      dplyr::mutate(opt_deg_free = spline_df) |>
      dplyr::bind_cols(meta_data) |> 
      dplyr::nest_by(
        path,
        study,
        assay,
        subtype,
        strain,
        # strain_short,
        vaccine_type,
        season,
        subtype_season
      )
    # print(mcmc_summary)
    
    # plot traces for the underlying Stan chains
    #   rstan::traceplot(
    #   stan_fit_normal$stanfit,
    #   inc_warmup = FALSE
    # )
    
    #   rstan::traceplot(
    #   stan_fit_cauchy$stanfit,
    #   inc_warmup = FALSE
    # )
    
  } else {
    mcmc_summary <- NA
  }
  
  ## rmse posterior distributions ----
  rmse_posterior_cauchy <- rmse_anova_cauchy |>
    # take a random sample from the posterior distribution
    # set the seed again to be reproducible
    broom::tidy(seed = 123) |>
    dplyr::mutate(
      model = dplyr::case_when(
        model == "spline_lm" ~ paste0("Spline"),
        model == "lm_lm" ~ "Linear",
        model == "sigmoid_nls" ~ "Sigmoid",
        TRUE ~ model
      )
    )
  
  # rmse_posterior_normal <- rmse_anova_normal |>
  #   # take a random sample from the posterior distribution
  #   # set the seed again to be reproducible
  #   broom::tidy(seed = 123) |>
  #   dplyr::mutate(
  #     model = dplyr::case_when(
  #       model == "spline_lm" ~ paste0("Spline"),
  #       model == "lm_lm" ~ "Linear",
  #       model == "sigmoid_nls" ~ "Sigmoid",
  #       TRUE ~ model
  #     )
  #   )
  
  # rmse_posterior_gamma <- rmse_anova_gamma |>
  #   # take a random sample from the posterior distribution
  #   # set the seed again to be reproducible
  #   broom::tidy(seed = 123) |>
  #   dplyr::mutate(
  #     model = dplyr::case_when(
  #       model == "spline_lm" ~ paste0("Spline"),
  #       model == "lm_lm" ~ "Linear",
  #       model == "sigmoid_nls" ~ "Sigmoid",
  #       TRUE ~ model
  #     )
  #   )
  
  # rmse_posterior_ss_cauchy <- rmse_anova_ss_cauchy |>
  #   # take a random sample from the posterior distribution
  #   # set the seed again to be reproducible
  #   broom::tidy(seed = 123) |>
  #   dplyr::mutate(
  #     model = dplyr::case_when(
  #       model == "spline_lm" ~ paste0("Spline"),
  #       model == "lm_lm" ~ "Linear",
  #       model == "sigmoid_nls" ~ "Sigmoid",
  #       TRUE ~ model
  #     )
  #   )
  
  non_linear_mods <- lm_best_spline_rset |> 
    dplyr::filter(wflow_id != "lm_lm") |> 
    dplyr::pull(wflow_id)
  
  ## compute difference of rmse posterior distributions ----
  function_posterior_delta <- function(rmse_anova, prior_i){
    
    posterior_delta <- tidyposterior::contrast_models(
      rmse_anova,
      seed = 123,
      list_1 = c(
        lm_best_spline_rset |> 
          dplyr::filter(wflow_id != "lm_lm") |> 
          dplyr::pull(wflow_id)
      ),
      list_2 = rep("lm_lm", non_linear_mods |> length())
    ) |>
      dplyr::mutate(
        dplyr::across(
          .cols = c(model_1, model_2),
          .fns = ~ dplyr::case_when(
            .x == "spline_lm" ~ paste0("Spline"),
            .x == "lm_lm" ~ "Linear",
            .x == "sigmoid_nls" ~ "Sigmoid",
            TRUE ~ .x
          )
        ),
        contrast = paste0(model_1, " vs ", model_2),
        dplyr::across(
          .cols = c(model_1, model_2),
          .fns = ~ dplyr::case_when(
            .x == "Spline" ~ paste0("Spline (", spline_df, ")"),
            TRUE ~ .x
          )
        ),
        prior_intercept = prior_i
      )
    
    return(posterior_delta)
  }
  
  posterior_delta_cauchy <- function_posterior_delta(rmse_anova_cauchy, "Cauchy")
  # posterior_delta_normal <- function_posterior_delta(rmse_anova_normal, "Normal")
  # posterior_delta_gamma <- function_posterior_delta(rmse_anova_gamma, "Gamma")
  # posterior_delta_ss_cauchy <- function_posterior_delta(rmse_anova_cauchy, "Scaled and shifted Cauchy")
  
  function_posterior_delta_summary <- function(posterior_delta, prior_i) {
    
    posterior_delta_summary <- dplyr::full_join(
      posterior_delta |>
        summary(prob = 0.95),
      posterior_delta |>
        dplyr::group_by(contrast) |>
        tidybayes::median_qi(difference, .width = 0.95) |>
        dplyr::rename(
          median = difference,
          median_lower = .lower,
          median_upper = .upper,
          median_interval = .interval
        ) |> 
        dplyr::mutate(
          contrast = dplyr::if_else(
            contrast == "Spline vs Linear", paste0("Spline (", spline_df, ") vs Linear"),
            contrast
          )
        ),
      by = dplyr::join_by(contrast)
    ) |>
      dplyr::select(
        -dplyr::contains("pract"), -size, -.width, -.point
      ) |>
      dplyr::bind_cols(meta_data) |>
      dplyr::mutate(
        best_deg_free = spline_df,
        best_1se_deg_free = best_1se_deg_free |> dplyr::pull(spline_df),
      ) |> 
      dplyr::select(
        path:best_1se_deg_free,
        dplyr::everything()
      ) |>
      dplyr::mutate(
        nobs = nrow(data),
        prior_intercept = prior_i, 
        .after = 1
      ) 
    
    return(posterior_delta_summary)
  }
  
  posterior_delta_summary_cauchy <- function_posterior_delta_summary(posterior_delta_cauchy, "Cauchy")
  # posterior_delta_summary_normal <- function_posterior_delta_summary(posterior_delta_normal, "Normal") 
  # posterior_delta_summary_gamma <- function_posterior_delta_summary(posterior_delta_gamma, "Gamma") 
  # posterior_delta_summary_ss_cauchy <- function_posterior_delta_summary(posterior_delta_ss_cauchy, "Scaled and shifted Cauchy")
  
  #-----------------------------------#
  # ASSEMBLE RESULTS ----
  #-----------------------------------#
  # return list of results ----
  return(
    list(
      id_info = meta_data |>
        dplyr::mutate(
          nobs = nrow(data),
          best_deg_free = spline_df,
          best_1se_deg_free = best_1se_deg_free |> dplyr::pull(spline_df),
          sigmoid_failed = dplyr::if_else(is.null(fitted_sigmoid), T, F),
          a_start = a_params$init,
          a_min = a_params$lwr,
          a_max = a_params$upr,
          d_start = d_params$init,
          d_min = d_params$lwr,
          d_max = d_params$upr,
          b_start = b_params$init,
          b_min = b_params$lwr,
          b_max = b_params$upr,
          c_start = c_params$init,
          c_min = c_params$lwr,
          c_max = c_params$upr
        ),
      study = study_id,
      assay = assay_id,
      subtype = subtype_id,
      strain = strain_id,
      # strain_short = strain_short_id,
      vaccine_type = vaccine_id,
      season = season_id,
      subtype_season = subtype_season_id,
      mod_preds = meta_data |>
        dplyr::bind_cols(preds) |>
        dplyr::mutate(opt_deg_free = spline_df, .before = 1),
      mod_tidy = dplyr::bind_rows(
        tibble::tibble(
          model = "Linear",
          fitted_lm |>
            broom::tidy(conf.int = TRUE, conf.level = 0.95)
        ),
        if (!is.null(fitted_sigmoid)) {
          tibble::tibble(
            model = "Sigmoid",
            fitted_sigmoid |> broom::tidy()
          )
        } else {
          tibble::tibble(model = "Sigmoid")
        },
        tibble::tibble(
          model = "Natural cubic spline",
          opt_deg_free = spline_df,
          fitted_best_spline |> broom::tidy(conf.int = TRUE, conf.level = 0.95)
        )
      ) |>
        dplyr::mutate(nobs = nrow(data)) |>
        dplyr::rename(lower_ci = conf.low, upper_ci = conf.high) |>
        dplyr::bind_cols(meta_data),
      mod_glance = dplyr::bind_rows(
        tibble::tibble(model = "Linear", fitted_lm |> broom::glance()),
        if (!is.null(fitted_sigmoid)) {
          tibble::tibble(model = "Sigmoid", fitted_sigmoid |> broom::glance())
        } else {
          tibble::tibble(model = "Sigmoid")
        },
        tibble::tibble(
          model = "Natural cubic spline",
          opt_deg_free = spline_df,
          fitted_best_spline |> broom::glance()
        )
      ) |>
        dplyr::bind_cols(meta_data),
      spline_df = spline_df,
      # best spline deg_free by lowest rmse
      opt_deg_free = meta_data |>
        dplyr::mutate(
          best_deg_free = spline_df,
          best_1se_deg_free = best_1se_deg_free |> dplyr::pull(spline_df)
        ),
      in_sample_gof = meta_data |>
        dplyr::mutate(opt_deg_free = spline_df) |> 
        dplyr::bind_cols(in_sample_gof),
      rmse_cv = rmse_cv |>
        dplyr::bind_cols(meta_data) |>
        dplyr::mutate(opt_deg_free = spline_df),
      rmse_fold_est = rmse_fold_est |>
        dplyr::bind_cols(meta_data) |>
        dplyr::mutate(opt_deg_free = spline_df),
      
      rmse_posterior_summary_cauchy = meta_data |>
        dplyr::bind_cols(rmse_posterior_cauchy |> summary(prob = 0.95)) |>
        dplyr::mutate(
          prior_intercept = "Cauchy",
          best_deg_free = spline_df,
          best_1se_deg_free = best_1se_deg_free |> dplyr::pull(spline_df)
        ),
      # rmse_posterior_summary_normal = meta_data |>
      #   dplyr::bind_cols(rmse_posterior_normal |> summary(prob = 0.95)) |>
      #   dplyr::mutate(
      #     prior_intercept = "Normal",
      #     best_deg_free = spline_df,
      #     best_1se_deg_free = best_1se_deg_free |> dplyr::pull(spline_df)
      #   ),
      # rmse_posterior_summary_gamma = meta_data |>
      #   dplyr::bind_cols(rmse_posterior_gamma |> summary(prob = 0.95)) |>
      #   dplyr::mutate(
      #     prior_intercept = "Gamma",
      #     best_deg_free = spline_df,
      #     best_1se_deg_free = best_1se_deg_free |> dplyr::pull(spline_df)
      #   ),
      # rmse_posterior_summary_ss_cauchy = meta_data |>
      #   dplyr::bind_cols(rmse_posterior_ss_cauchy |> summary(prob = 0.95)) |>
      #   dplyr::mutate(
      #     prior_intercept = "Scaled and shifted Cauchy",
      #     best_deg_free = spline_df,
      #     best_1se_deg_free = best_1se_deg_free |> dplyr::pull(spline_df)
      #   ),
      
      rmse_posterior_cauchy = rmse_posterior_cauchy |>
        dplyr::mutate(opt_deg_free = spline_df) |>
        dplyr::bind_cols(meta_data) |> 
        dplyr::nest_by(
          path,
          study,
          assay,
          subtype,
          strain,
          # strain_short,
          vaccine_type,
          season,
          subtype_season
        ),
      # rmse_posterior_normal = rmse_posterior_normal |>
      #   dplyr::mutate(opt_deg_free = spline_df) |>
      #   dplyr::bind_cols(meta_data) |> 
      #   dplyr::nest_by(
      #     path,
      #     study,
      #     assay,
      #     subtype,
      #     strain,
      #     # strain_short,
      #     vaccine_type,
      #     season,
      #     subtype_season
      #   ),
      # rmse_posterior_gamma = rmse_posterior_gamma |>
      #   dplyr::mutate(opt_deg_free = spline_df) |>
      #   dplyr::bind_cols(meta_data) |> 
      #   dplyr::nest_by(
      #     path,
      #     study,
      #     assay,
      #     subtype,
      #     strain,
      #     # strain_short,
      #     vaccine_type,
      #     season,
      #     subtype_season
      #   ),
      # rmse_posterior_ss_cauchy = rmse_posterior_ss_cauchy |>
      #   dplyr::mutate(opt_deg_free = spline_df) |>
      #   dplyr::bind_cols(meta_data) |> 
      #   dplyr::nest_by(
      #     path,
      #     study,
      #     assay,
      #     subtype,
      #     strain,
      #     # strain_short,
      #     vaccine_type,
      #     season,
      #     subtype_season
      #   ),
      
      posterior_delta_summary_cauchy = posterior_delta_summary_cauchy,
      # posterior_delta_summary_normal = posterior_delta_summary_normal,
      # posterior_delta_summary_gamma = posterior_delta_summary_gamma,
      # posterior_delta_summary_ss_cauchy = posterior_delta_summary_ss_cauchy,
      
      posterior_delta_cauchy = posterior_delta_cauchy |>
        dplyr::mutate(opt_deg_free = spline_df) |>
        dplyr::bind_cols(meta_data) |> 
        dplyr::nest_by(
          path,
          study,
          assay,
          subtype,
          strain,
          # strain_short,
          vaccine_type,
          season,
          subtype_season
        ),
      # posterior_delta_normal = posterior_delta_normal |>
      #   dplyr::mutate(opt_deg_free = spline_df) |>
      #   dplyr::bind_cols(meta_data) |> 
      #   dplyr::nest_by(
      #     path,
      #     study,
      #     assay,
      #     subtype,
      #     strain,
      #     # strain_short,
      #     vaccine_type,
      #     season,
      #     subtype_season
      #   ),
      # posterior_delta_gamma = posterior_delta_gamma |>
      #   dplyr::mutate(opt_deg_free = spline_df) |>
      #   dplyr::bind_cols(meta_data) |> 
      #   dplyr::nest_by(
      #     path,
      #     study,
      #     assay,
      #     subtype,
      #     strain,
      #     # strain_short,
      #     vaccine_type,
      #     season,
      #     subtype_season
      #   ),
      # posterior_delta_ss_cauchy = posterior_delta_ss_cauchy |>
      #   dplyr::mutate(opt_deg_free = spline_df) |>
      #   dplyr::bind_cols(meta_data) |> 
      #   dplyr::nest_by(
      #     path,
      #     study,
      #     assay,
      #     subtype,
      #     strain,
      #     # strain_short,
      #     vaccine_type,
      #     season,
      #     subtype_season
      #   ),
      mcmc_summary = mcmc_summary 
    )
  )
}
