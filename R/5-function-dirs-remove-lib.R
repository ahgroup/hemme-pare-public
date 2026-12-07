function_dirs_remove_lib <- function(tables) {
  
  # ---- specify root directory ----
  results_path <- base::file.path(here::here("results"))
  
  # ---- check if path exists ----
  if (!base::dir.exists(results_path)) {
    base::stop("The 'results' directory does not exist at: ", results_path)
  }
  
  # ---- identify all subdirectories ----
  all_dirs <- base::list.dirs(
    path = results_path,
    full.names = TRUE,
    recursive = TRUE
  )
  
  lib_dirs <- all_dirs[
    base::basename(all_dirs) == "lib"
  ]
  
  # ---- delete matched directories ----
  if (length(lib_dirs) == 0) {
    base::message("No 'lib' directories found.")
  } else {
    base::message("Found ", length(lib_dirs), " 'lib directories.")
    base::print(lib_dirs)
    
    base::sapply(
      lib_dirs,
      function(dir_path) {
        base::unlink(dir_path, recursive = TRUE, force = TRUE)
      }
    )
    
    base::message("Deletion complete.")
  }
}
