#' Utility Functions for spatialCNV
#'
#' Shared helper functions used across modules.
#'
#' @name utils
NULL

#' Load Built-in Cytoband Data
#'
#' Loads the hg38 cytoband reference from inst/extdata.
#'
#' @return Data.frame with columns: chr, start, end, band, stain
#'
#' @keywords internal
load_cytoband_data <- function() {
  cyto_file <- system.file("extdata", "hg38_cytoband.tsv", package = "spatialCNV")

  # Also check local inst/extdata for development
  if (cyto_file == "" || !file.exists(cyto_file)) {
    local_file <- file.path("inst", "extdata", "hg38_cytoband.tsv")
    if (file.exists(local_file)) {
      cyto_file <- local_file
    } else {
      stop("Cytoband file not found. Package may not be properly installed.")
    }
  }

  data.table::fread(cyto_file, header = FALSE,
                    col.names = c("chr", "start", "end", "band", "stain"))
}

#' Standardize Chromosome Names
#'
#' Ensures chromosome names follow chr1, chr2, ..., chrX, chrY format.
#'
#' @param chr Character vector of chromosome names.
#'
#' @return Standardized chromosome names.
#'
#' @keywords internal
standardize_chr <- function(chr) {
  chr <- as.character(chr)
  # Add 'chr' prefix if missing
  needs_prefix <- !grepl("^chr", chr, ignore.case = TRUE)
  chr[needs_prefix] <- paste0("chr", chr[needs_prefix])
  # Standardize case
  chr <- gsub("^chr", "chr", chr, ignore.case = TRUE)
  chr
}

#' Get Chromosome Order
#'
#' Returns chromosomes in standard order for plotting.
#'
#' @param include_sex Logical. Include X and Y. Default TRUE.
#'
#' @return Character vector of chromosome names in order.
#'
#' @keywords internal
chr_order <- function(include_sex = TRUE) {
  chrs <- paste0("chr", 1:22)
  if (include_sex) {
    chrs <- c(chrs, "chrX", "chrY")
  }
  chrs
}

#' Check for Required Seurat Version
#'
#' Verifies Seurat v5+ is installed for layer syntax.
#'
#' @return Logical TRUE if Seurat v5+, FALSE otherwise.
#'
#' @keywords internal
check_seurat_version <- function() {
  if (!requireNamespace("Seurat", quietly = TRUE)) {
    return(FALSE)
  }
  version <- packageVersion("Seurat")
  version >= "5.0.0"
}

#' Extract Expression Matrix from Seurat
#'
#' Helper to extract expression data handling Seurat v4 vs v5 syntax.
#'
#' @param seurat_obj Seurat object.
#' @param genes Character vector of genes to extract.
#' @param assay Assay name. Default "RNA".
#' @param layer Layer/slot name. Default "data".
#'
#' @return Expression matrix (genes x cells).
#'
#' @keywords internal
get_expression <- function(seurat_obj, genes = NULL, assay = "RNA", layer = "data") {
  if (check_seurat_version()) {
    # Seurat v5 syntax
    expr <- Seurat::GetAssayData(seurat_obj, assay = assay, layer = layer)
  } else {
    # Seurat v4 syntax
    expr <- Seurat::GetAssayData(seurat_obj, assay = assay, slot = layer)
  }

  if (!is.null(genes)) {
    genes_found <- intersect(genes, rownames(expr))
    if (length(genes_found) < length(genes)) {
      missing <- setdiff(genes, genes_found)
      warning(sprintf("%d genes not found: %s",
                      length(missing),
                      paste(head(missing, 5), collapse = ", ")))
    }
    expr <- expr[genes_found, , drop = FALSE]
  }

  as.matrix(expr)
}

#' Create Color Scale for CNV Plots
#'
#' Generates a diverging blue-white-red color palette.
#'
#' @param n Number of colors. Default 100.
#' @param limits Numeric vector of length 2 for scale limits. Default c(-3, 3).
#'
#' @return Vector of colors.
#'
#' @keywords internal
cnv_colors <- function(n = 100, limits = c(-3, 3)) {
  grDevices::colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(n)
}

#' Safe Division with Floor
#'
#' Division that applies a minimum value to the denominator.
#'
#' @param x Numerator.
#' @param y Denominator.
#' @param min_y Minimum value for y. Default 0.01.
#'
#' @return x / max(y, min_y)
#'
#' @keywords internal
safe_divide <- function(x, y, min_y = 0.01) {
  x / pmax(y, min_y)
}

#' Subsample Cells Stratified by Group
#'
#' Subsamples cells maintaining group proportions.
#'
#' @param cell_ids Character vector of cell IDs.
#' @param groups Factor or character vector of group labels.
#' @param n_total Target total number of cells.
#' @param n_per_group Optional: fixed number per group instead of proportional.
#'
#' @return Character vector of sampled cell IDs.
#'
#' @keywords internal
stratified_sample <- function(cell_ids, groups, n_total = 4000, n_per_group = NULL) {
  df <- data.frame(cell_id = cell_ids, group = groups, stringsAsFactors = FALSE)

  if (!is.null(n_per_group)) {
    # Fixed per group
    sampled <- do.call(rbind, lapply(split(df, df$group), function(x) {
      if (nrow(x) <= n_per_group) return(x)
      x[sample(nrow(x), n_per_group), ]
    }))
  } else {
    # Proportional
    if (nrow(df) <= n_total) return(cell_ids)
    frac <- n_total / nrow(df)
    sampled <- do.call(rbind, lapply(split(df, df$group), function(x) {
      n_sample <- max(1, round(nrow(x) * frac))
      if (nrow(x) <= n_sample) return(x)
      x[sample(nrow(x), n_sample), ]
    }))
  }

  sampled$cell_id
}
