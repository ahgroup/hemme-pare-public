# https://stackoverflow.com/questions/57175351/flextable-autofit-in-a-rmarkdown-to-word-doc-causes-table-to-go-outside-page-mar

function_manuscript_fit_flextable_to_page <- function(ft, pgwidth = 6.5){
  
  ft_out <- flextable::autofit(ft)
  
  ft_out <- flextable::width(
    ft_out,
    width = (dim(ft_out)$widths*pgwidth) /
      (flextable::flextable_dim(ft_out)$widths)
  )
  return(ft_out)
}