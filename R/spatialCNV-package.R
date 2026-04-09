#' @keywords internal
"_PACKAGE"

#' @importFrom stats binomial median p.adjust
#' @importFrom utils head packageVersion read.csv read.table
#' @importFrom rlang .data
#' @importFrom ggplot2 theme_void
#' @import ggplot2
NULL

# Suppress R CMD check NOTEs for ggplot2 aes() variables
utils::globalVariables(c(
  "cnv_burden", "confidence", "count", "effect_size", "facet_var", "gene",
  "group", "log2fc", "pct", "probe_id", "start", "validated_label", "value",
  "x", "y", "z_score"
))
