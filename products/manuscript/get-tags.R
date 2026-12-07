# supplement tables/ figures ----
# load qmd text
supplement_text <- readr::read_file(here::here("products/manuscript/supplement.qmd"))
main_text <- readr::read_file(here::here("products/manuscript/manuscript.qmd"))

## in order to work as written, figures and tables must be call using `label:`
# ```{r}
# #| label: fig-...
# ```

# make unique figure/ table labels based on order figures/ tables appear in text ----
function_make_tags <- function(text, supplemental = TRUE) {
  tagged <- tibble::tibble(
    tag = c(
      stringr::str_extract_all(
        text, "label: fig-[a-zA-Z0-9_-]+"
      ) |>
        unlist(),
      stringr::str_extract_all(
        text, "label: tbl-[a-zA-Z0-9_-]+"
      ) |>
        unlist()
    )
  ) |>
    dplyr::mutate(
      tag = stringr::str_remove(tag, "label: "),
      type = dplyr::if_else(stringr::str_detect(tag, "fig"), "Figure", "Table")
    )
  
  supplemental <- isTRUE(supplemental)
  
  if (supplemental) {
    tagged <- tagged |>
      dplyr::mutate(type = paste("Supplemental", type))
  }
  
  tagged <- tagged |>
    dplyr::group_by(type) |>
    dplyr::mutate(
      rowid = dplyr::row_number(), # get figure/table number
      lab = paste(type, rowid) # add label with number
    ) |>
    dplyr::ungroup() |>
    dplyr::select(-rowid, -type)
  
  return(tagged)
}

main_tags <- function_make_tags(main_text, supplemental = F)
supp_tags <- function_make_tags(supplement_text, supplemental = T)

# make functions for use in document ----
function_tag <- function(tag_id, lab) {
  tag_id$lab[tag_id$tag == lab]
}

# Use function in-line ----
# `r function_tag(main_tag_id, "tbl-study-overview")`
# function_tag(main_tags, "tbl-study-overview")
#
# # `r function_tag(main_tag_id, "tbl-study-overview")`
# function_tag(main_tags, "fig-parameter-hai-subtype")