#' Probe Design Module for spatialCNV
#'
#' Functions to create CNV probe regions from various sources:
#' - Guided probes from genetics reports
#' - Pan-cancer probes from recurrent CNV databases
#' - Tiling probes for genome-wide discovery
#'
#' @name probe_design
#' @importFrom data.table fread
#' @importFrom dplyr filter mutate arrange group_by summarise
NULL

#' Create Guided Probes from Genetics Report
#'
#' Creates patient-specific CNV probes based on a genetics report containing
#' known copy number alterations.
#'
#' @param report A data.frame or path to CSV with columns: gene, chr, event_type (GAIN/LOSS).
#'   Optional columns: cytoband, copy_number, description.
#' @param gene_coords Gene coordinate data.frame or result from load_gene_coordinates().
#'   If NULL, uses built-in hg38 gene positions.
#' @param expand_mb Numeric. Megabases to expand beyond gene boundaries. Default 5.
#' @param use_cytoband Logical. Expand to cytoband boundaries. Default TRUE.
#' @param merge_overlapping Logical. Merge overlapping probes of same event type. Default TRUE.
#' @param min_genes Minimum genes to keep a probe. Default 1.
#'
#' @return A spatialCNV_probes S3 object (data.frame with class attribute) containing:
#'   probe_id, chr, start, end, event_type, source_genes, cytoband
#'
#' @export
#' @examples
#' \dontrun{
#' report_path <- system.file("extdata", "example_genetics_report.csv", package = "spatialCNV")
#' report <- read.csv(report_path)
#' probes <- create_guided_probes(report)
#' }
create_guided_probes <- function(report,
                                  gene_coords = NULL,
                                  expand_mb = 5,
                                  use_cytoband = TRUE,
                                  merge_overlapping = TRUE,
                                  min_genes = 1) {

  # Load report if path provided

  if (is.character(report)) {
    if (!file.exists(report)) {
      stop("Report file not found: ", report)
    }
    report <- read.csv(report, stringsAsFactors = FALSE)
  }

  # Validate required columns
  required_cols <- c("gene", "chr", "event_type")
  # Handle case-insensitive column matching
  names(report) <- tolower(names(report))
  missing_cols <- setdiff(required_cols, names(report))
  if (length(missing_cols) > 0) {
    stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
  }

  # Standardize event_type
  report$event_type <- toupper(report$event_type)
  if (!all(report$event_type %in% c("GAIN", "LOSS"))) {
    stop("event_type must be 'GAIN' or 'LOSS'")
  }

  # Standardize chromosome names
  report$chr <- standardize_chr(report$chr)

  # Load cytoband data for region expansion
  cytoband_data <- NULL
  if (use_cytoband) {
    cytoband_data <- load_cytoband_data()
  }

  # Create probes for each gene/region
  probes_list <- list()

  for (i in seq_len(nrow(report))) {
    gene <- report$gene[i]
    chr <- report$chr[i]
    event_type <- report$event_type[i]
    cytoband <- if ("cytoband" %in% names(report)) report$cytoband[i] else NA

    # Get region bounds
    if (!is.null(cytoband_data) && !is.na(cytoband) && nchar(cytoband) > 0) {
      # Use cytoband to define region
      region <- get_cytoband_region(chr, cytoband, cytoband_data)
      if (!is.null(region)) {
        start <- region$start
        end <- region$end
      } else {
        # Fall back to expansion around gene
        start <- 0
        end <- expand_mb * 1e6 * 2
      }
    } else {
      # Use gene position + expansion
      if (!is.null(gene_coords)) {
        gene_row <- gene_coords[gene_coords$gene == gene & gene_coords$chr == chr, ]
        if (nrow(gene_row) > 0) {
          gene_start <- gene_row$start[1]
          gene_end <- gene_row$end[1]
          start <- max(0, gene_start - expand_mb * 1e6)
          end <- gene_end + expand_mb * 1e6
        } else {
          warning("Gene not found in coordinates: ", gene, ". Using cytoband if available.")
          next
        }
      } else {
        # No gene coords - use cytoband-based estimation
        start <- 0
        end <- expand_mb * 1e6 * 2
      }
    }

    # Create probe ID
    cytoband_str <- if (!is.na(cytoband) && nchar(cytoband) > 0) {
      cytoband
    } else {
      paste0(gsub("chr", "", chr), "_", round(start/1e6), "_", round(end/1e6))
    }
    probe_id <- paste0(cytoband_str, "_", tolower(event_type))

    probes_list[[i]] <- data.frame(
      probe_id = probe_id,
      chr = chr,
      start = as.integer(start),
      end = as.integer(end),
      event_type = event_type,
      source_genes = gene,
      cytoband = if (!is.na(cytoband)) cytoband else "",
      stringsAsFactors = FALSE
    )
  }

  probes <- do.call(rbind, probes_list)

  # Merge overlapping probes if requested
  if (merge_overlapping && nrow(probes) > 1) {
    probes <- merge_overlapping_probes(probes)
  }

  # Add class
  class(probes) <- c("spatialCNV_probes", "data.frame")

  probes
}

#' Create Pan-Cancer Probes from Recurrent CNV Database
#'
#' Creates probes based on literature-defined recurrent copy number alterations
#' for a specific cancer type.
#'
#' @param cancer_type Character. Cancer type to load probes for. Currently supports "breast".
#' @param min_frequency Numeric. Minimum population frequency (0-100) to include. Default 10.
#'
#' @return A spatialCNV_probes S3 object
#'
#' @export
#' @examples
#' probes <- create_pancancer_probes("breast")
create_pancancer_probes <- function(cancer_type = "breast",
                                     min_frequency = 10) {
  # Validate cancer type
  supported_types <- c("breast")
  if (!cancer_type %in% supported_types) {
    stop("Unsupported cancer type: ", cancer_type,
         ". Supported types: ", paste(supported_types, collapse = ", "))
  }

  # Load built-in CNV data
  cnv_file <- system.file("extdata", paste0(cancer_type, "_cancer_cnvs.csv"),
                          package = "spatialCNV")

  # Also check local inst/extdata for development
  if (cnv_file == "" || !file.exists(cnv_file)) {
    local_file <- file.path("inst", "extdata", paste0(cancer_type, "_cancer_cnvs.csv"))
    if (file.exists(local_file)) {
      cnv_file <- local_file
    } else {
      stop("CNV database not found for: ", cancer_type)
    }
  }

  cnv_data <- read.csv(cnv_file, stringsAsFactors = FALSE)

  # Filter by frequency
  if ("frequency_percent" %in% names(cnv_data)) {
    cnv_data <- cnv_data[cnv_data$frequency_percent >= min_frequency, ]
  }

  # Standardize to probe format
  probes <- data.frame(
    probe_id = cnv_data$region_id,
    chr = standardize_chr(cnv_data$chr),
    start = as.integer(cnv_data$start),
    end = as.integer(cnv_data$end),
    event_type = toupper(cnv_data$event_type),
    source_genes = if ("key_genes" %in% names(cnv_data)) cnv_data$key_genes else "",
    cytoband = if ("cytoband" %in% names(cnv_data)) cnv_data$cytoband else "",
    frequency = if ("frequency_percent" %in% names(cnv_data)) cnv_data$frequency_percent else NA,
    stringsAsFactors = FALSE
  )

  class(probes) <- c("spatialCNV_probes", "data.frame")

  probes
}

#' Create Tiling Probes for Genome-Wide Analysis
#'
#' Creates evenly-spaced probes across the genome for discovery analysis.
#' Probes without sufficient genes are automatically excluded.
#'
#' @param gene_coords Gene coordinate data.frame with columns: gene, chr, start, end.
#' @param bin_size_mb Numeric. Size of each bin in megabases. Default 50.
#' @param min_genes Integer. Minimum genes required per bin. Default 3.
#' @param chromosomes Character vector. Which chromosomes to include.
#'   Default: chr1-22, chrX.
#'
#' @return A spatialCNV_probes S3 object with event_type = "UNKNOWN"
#'
#' @export
#' @examples
#' \dontrun{
#' gene_coords <- load_gene_coordinates("path/to/gene_order.txt")
#' probes <- create_tiling_probes(gene_coords, bin_size_mb = 50)
#' }
create_tiling_probes <- function(gene_coords,
                                  bin_size_mb = 50,
                                  min_genes = 3,
                                  chromosomes = NULL) {

  if (is.null(chromosomes)) {
    chromosomes <- paste0("chr", c(1:22, "X"))
  }

  # Standardize chromosome names in gene_coords
  gene_coords$chr <- standardize_chr(gene_coords$chr)

  # Filter to specified chromosomes
  gene_coords <- gene_coords[gene_coords$chr %in% chromosomes, ]

  # Get chromosome sizes from gene positions
  chr_sizes <- tapply(gene_coords$end, gene_coords$chr, max)

  bin_size <- bin_size_mb * 1e6
  probes_list <- list()

  for (chr in chromosomes) {
    if (!chr %in% names(chr_sizes)) next

    chr_end <- chr_sizes[chr]
    bin_starts <- seq(0, chr_end, by = bin_size)

    for (bin_start in bin_starts) {
      bin_end <- min(bin_start + bin_size, chr_end)

      # Count genes in this bin
      genes_in_bin <- gene_coords[
        gene_coords$chr == chr &
          gene_coords$start >= bin_start &
          gene_coords$start < bin_end,
      ]

      if (nrow(genes_in_bin) >= min_genes) {
        chr_num <- gsub("chr", "", chr)
        probe_id <- sprintf("%s_%d_%dMb", chr_num, bin_start/1e6, bin_end/1e6)

        probes_list[[length(probes_list) + 1]] <- data.frame(
          probe_id = probe_id,
          chr = chr,
          start = as.integer(bin_start),
          end = as.integer(bin_end),
          event_type = "UNKNOWN",
          source_genes = paste(genes_in_bin$gene, collapse = ";"),
          cytoband = "",
          n_genes = nrow(genes_in_bin),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  if (length(probes_list) == 0) {
    warning("No bins passed the min_genes filter")
    probes <- data.frame(
      probe_id = character(),
      chr = character(),
      start = integer(),
      end = integer(),
      event_type = character(),
      source_genes = character(),
      cytoband = character(),
      stringsAsFactors = FALSE
    )
  } else {
    probes <- do.call(rbind, probes_list)
  }

  # Sort by chromosome and position
  chr_order <- paste0("chr", c(1:22, "X", "Y"))
  probes$chr <- factor(probes$chr, levels = chr_order)
  probes <- probes[order(probes$chr, probes$start), ]
  probes$chr <- as.character(probes$chr)

  class(probes) <- c("spatialCNV_probes", "data.frame")

  probes
}

#' Combine Multiple Probe Sets
#'
#' Merges probe sets from different sources, handling overlaps appropriately.
#'
#' @param ... spatialCNV_probes objects to combine
#' @param priority Character. How to handle overlaps: "first" (keep first), "guided" (prefer guided),
#'   "merge" (combine into single probe). Default "first".
#'
#' @return A combined spatialCNV_probes object
#'
#' @export
#' @examples
#' \dontrun{
#' guided <- create_guided_probes(report)
#' pancancer <- create_pancancer_probes("breast")
#' combined <- combine_probes(guided, pancancer)
#' }
combine_probes <- function(..., priority = "first") {
  probe_list <- list(...)

  if (length(probe_list) == 0) {
    stop("No probe sets provided")
  }

  # Validate all inputs are spatialCNV_probes
  for (i in seq_along(probe_list)) {
    if (!inherits(probe_list[[i]], "spatialCNV_probes")) {
      warning("Input ", i, " is not a spatialCNV_probes object, converting...")
      class(probe_list[[i]]) <- c("spatialCNV_probes", "data.frame")
    }
  }

  # Simple concatenation for now
  # TODO: Implement proper overlap handling based on priority
  combined <- do.call(rbind, probe_list)

  # Remove duplicate probe_ids, keeping first occurrence
  combined <- combined[!duplicated(combined$probe_id), ]

  # Sort by chromosome and position
  chr_order <- paste0("chr", c(1:22, "X", "Y"))
  combined$chr <- factor(combined$chr, levels = chr_order)
  combined <- combined[order(combined$chr, combined$start), ]
  combined$chr <- as.character(combined$chr)
  rownames(combined) <- NULL

  class(combined) <- c("spatialCNV_probes", "data.frame")

  combined
}

#' Merge Overlapping Probes
#'
#' Internal function to merge overlapping probes of the same event type.
#'
#' @param probes A probes data.frame
#' @return Merged probes data.frame
#' @keywords internal
merge_overlapping_probes <- function(probes) {
  # Group by chromosome and event_type
  merged_list <- list()

  for (chr in unique(probes$chr)) {
    for (event_type in unique(probes$event_type)) {
      subset_probes <- probes[probes$chr == chr & probes$event_type == event_type, ]

      if (nrow(subset_probes) <= 1) {
        merged_list[[length(merged_list) + 1]] <- subset_probes
        next
      }

      # Sort by start position
      subset_probes <- subset_probes[order(subset_probes$start), ]

      # Merge overlapping intervals
      current_probe <- subset_probes[1, ]
      result <- list()

      for (i in 2:nrow(subset_probes)) {
        next_probe <- subset_probes[i, ]

        # Check for overlap (with small gap tolerance of 1Mb)
        if (next_probe$start <= current_probe$end + 1e6) {
          # Merge
          current_probe$end <- max(current_probe$end, next_probe$end)
          current_probe$source_genes <- paste(
            current_probe$source_genes,
            next_probe$source_genes,
            sep = ";"
          )
          # Update probe_id to reflect merged region
          current_probe$probe_id <- paste0(
            current_probe$cytoband, "_",
            next_probe$cytoband, "_",
            tolower(event_type)
          )
        } else {
          result[[length(result) + 1]] <- current_probe
          current_probe <- next_probe
        }
      }
      result[[length(result) + 1]] <- current_probe
      merged_list <- c(merged_list, result)
    }
  }

  do.call(rbind, merged_list)
}

#' Get Cytoband Region Coordinates
#'
#' Internal helper to get start/end coordinates for a cytoband.
#'
#' @param chr Chromosome
#' @param cytoband Cytoband name (e.g., "11q13")
#' @param cytoband_data Cytoband data.frame
#' @return List with start, end, or NULL if not found
#' @keywords internal
get_cytoband_region <- function(chr, cytoband, cytoband_data) {
  chr <- standardize_chr(chr)

  # Parse cytoband to get arm and band
  # Format: 11q13 -> chr11, q arm, band 13
  # Or: 11q13.3 -> more specific

  # Get all bands for this chromosome
  chr_bands <- cytoband_data[cytoband_data$chr == chr, ]
  if (nrow(chr_bands) == 0) return(NULL)

  # Try exact match first
  matching <- chr_bands[grepl(paste0("^", gsub("\\.", "\\\\.", cytoband)), chr_bands$band), ]

  if (nrow(matching) == 0) {
    # Try partial match (e.g., "q13" matches "q13.1", "q13.2", etc.)
    # Extract the band pattern
    band_pattern <- sub("^\\d+", "", cytoband)  # Remove leading numbers
    matching <- chr_bands[grepl(paste0("^", band_pattern), chr_bands$band), ]
  }

  if (nrow(matching) == 0) return(NULL)

  list(
    start = min(matching$start),
    end = max(matching$end)
  )
}

#' Print method for spatialCNV_probes
#' @param x A spatialCNV_probes object
#' @param ... Additional arguments (ignored)
#' @export
print.spatialCNV_probes <- function(x, ...) {
  cat("spatialCNV Probe Set\n")
  cat("====================\n")
  cat(sprintf("Total probes: %d\n", nrow(x)))
  cat(sprintf("GAIN probes: %d\n", sum(x$event_type == "GAIN")))
  cat(sprintf("LOSS probes: %d\n", sum(x$event_type == "LOSS")))
  if ("UNKNOWN" %in% x$event_type) {
    cat(sprintf("UNKNOWN probes: %d\n", sum(x$event_type == "UNKNOWN")))
  }
  cat(sprintf("Chromosomes covered: %s\n",
              paste(unique(x$chr), collapse = ", ")))

  if ("n_genes" %in% names(x)) {
    cat(sprintf("Total genes mapped: %d\n", sum(x$n_genes, na.rm = TRUE)))
  }

  cat("\nTop probes:\n")
  # Use base R print to avoid recursion
  top_df <- as.data.frame(head(x[, c("probe_id", "chr", "event_type")], 6))
  print.data.frame(top_df, row.names = FALSE)
  invisible(x)
}

#' Summary method for spatialCNV_probes
#' @param object A spatialCNV_probes object
#' @param ... Additional arguments (ignored)
#' @export
summary.spatialCNV_probes <- function(object, ...) {
  cat("\nspatialCNV Probe Summary\n")
  cat("========================\n\n")

  cat("Event Type Distribution:\n")
  print(table(object$event_type))

  cat("\nChromosome Distribution:\n")
  print(table(object$chr))

  if ("n_genes" %in% names(object)) {
    cat("\nGenes per Probe:\n")
    print(summary(object$n_genes))
  }

  invisible(object)
}
