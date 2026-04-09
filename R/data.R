#' Built-in Data for spatialCNV
#'
#' The package includes several reference datasets as CSV/TSV files in
#' \code{inst/extdata/}. These are loaded internally by package functions
#' and can also be accessed directly via \code{system.file()}.
#'
#' Available files:
#' \itemize{
#'   \item \code{breast_cancer_cnvs.csv} - Recurrent breast cancer CNV regions
#'   \item \code{example_genetics_report.csv} - Example genetics report format
#'   \item \code{hg38_cytoband.tsv} - Cytoband coordinates (hg38)
#' }
#'
#' @name spatialCNV-data
#' @examples
#' # Load the built-in breast cancer CNVs
#' bc_cnvs <- read.csv(system.file("extdata", "breast_cancer_cnvs.csv",
#'                                  package = "spatialCNV"))
#' head(bc_cnvs)
NULL
