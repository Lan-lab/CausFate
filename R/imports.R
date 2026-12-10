# Rcpp registers C callables at load time.
#' @importFrom Rcpp evalCpp
#' @importFrom graphics title
#' @importFrom stats setNames
#' @importFrom utils head modifyList
NULL

# Columns evaluated by dplyr/tidyr, the magrittr placeholder and foreach indices.
utils::globalVariables(c(".", "arc", "dist", "edge", "freq", "from", "gene_id",
                         "i", "i_smpl", "k", "param", "to"))
