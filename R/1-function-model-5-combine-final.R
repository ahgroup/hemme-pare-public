function_model_combine <- function(models, model_prefix, results_dirs, sensitivity = FALSE){
  
  # define suffix once
  suffix <- if (isTRUE(sensitivity)) "-sens" else ""
  
  # read in compressed model files in output folder that start with model prefix and end with a number
  files <- list.files(
    path = here::here("results/output"),
    pattern = paste0(model_prefix, "-\\d+\\", suffix, ".rds\\.xz$"),
    full.names = TRUE
  )
  
  files <- files[!stringr::str_detect(files, "-all|-delta\\.rds\\.xz$")]
  
  # read each file and flatten into one combined list
  combined <- files |> 
    purrr::map(function(file) {
      obj <- readRDS(file)
      
      # just take the models list
      return(obj)
    }) |> 
    purrr::list_rbind()
  
  return(combined)
}