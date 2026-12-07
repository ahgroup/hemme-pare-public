# targets-friendly model fitting function
function_model_orchestrate <- function(study_data, split_group, x_var, y_var, max_deg_free, model_prefix, nonlinear_reg, function_nls_preds, sigmoid_formula) {
  
  # fit models row by row
  models <- study_data |>
    dplyr::mutate(
      model = purrr::pmap(list(data, index), function(.x, .i) {
        function_model_lm_sigmoid_ncs(
          data = .x,
          x_var = x_var,
          y_var = y_var,
          max_deg_free = max_deg_free,
          nonlinear_reg = nonlinear_reg,
          function_nls_preds = function_nls_preds,
          sigmoid_formula = sigmoid_formula
        )})
    )

  return(
    list(
      split_group = split_group,
      outcome = y_var,
      model_type = model_prefix,
      results = models
    )
  )
}