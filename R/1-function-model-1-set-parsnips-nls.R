# https://bitsofanalytics.org/posts/tidymodels-mm/tidymodels_mm.html

setup_nonlinear_reg <- function() {
  try({
    parsnip::set_new_model("nonlinear_reg")
  }, silent = TRUE)
  
  try({
    parsnip::set_model_mode(model = "nonlinear_reg", mode = "regression")
    parsnip::set_model_engine("nonlinear_reg", mode = "regression", eng = "nls")
    parsnip::set_dependency("nonlinear_reg", eng = "nls", pkg = "stats")
    
    nonlinear_reg <<- function(mode = "regression", start = NULL, algorithm = NULL,
                    lower = NULL, upper = NULL, control = NULL) {
             if (mode != "regression") rlang::abort("`mode` should be 'regression'")
             args <- list(
               start = rlang::enquo(start),
               algorithm = rlang::enquo(algorithm),
               lower = rlang::enquo(lower),
               upper = rlang::enquo(upper),
               control = rlang::enquo(control)
             )
             parsnip::new_model_spec(
               "nonlinear_reg",
               args = args,
               mode = mode,
               engine = NULL,
               eng_args = NULL,
               method = NULL
             )
           }
    
    parsnip::set_fit(
      model = "nonlinear_reg",
      eng = "nls",
      mode = "regression",
      value = list(
        interface = "formula",
        protect = c("formula", "data"),
        func = c(pkg = "stats", fun = "nls"),
        defaults = list()
      )
    )
    
    parsnip::set_encoding(
      model = "nonlinear_reg",
      eng = "nls",
      mode = "regression",
      options = list(
        predictor_indicators = "none",
        compute_intercept = FALSE,
        remove_intercept = FALSE,
        allow_sparse_x = FALSE
      )
    )
    
    response_info <- list(
      pre = NULL,
      post = NULL,
      func = c(fun = "predict"),
      args = list(
        object = quote(object$fit),
        newdata = quote(new_data)
      )
    )
    
    parsnip::set_pred(
      model = "nonlinear_reg",
      eng = "nls",
      mode = "regression",
      type = "numeric",
      value = response_info
    )
    
  }, silent = TRUE)
  
  return(nonlinear_reg)
}