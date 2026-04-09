#' Gene Mapping Module for spatialCNV
#'
#' Functions to load gene coordinates and map panel genes to probe regions.
#'
#' @name gene_mapping
NULL

#' Load Gene Coordinates
#'
#' Loads genomic coordinates for genes. Can use a user-provided file or
#' auto-map gene symbols using built-in hg38 annotations.
#'
#' @param file Path to gene coordinate file. Supports multiple formats:
#'   - Tab-separated with columns: gene, chr, start, end (or Gene, Chr, Start, End)
#'   - InferCNV gene_order.txt format
#'   If NULL, uses built-in hg38 coordinates (requires genes parameter).
#' @param genes Character vector of gene symbols to look up (if file is NULL).
#' @param genome Character. Genome build. Currently only "hg38" supported.
#'
#' @return A data.frame with columns: gene, chr, start, end
#'
#' @export
#' @examples
#' \dontrun{
#' coords <- load_gene_coordinates("path/to/gene_order.txt")
#' }
load_gene_coordinates <- function(file = NULL,
                                   genes = NULL,
                                   genome = "hg38") {

  if (is.null(file) && is.null(genes)) {
    stop("Either 'file' or 'genes' must be provided")
  }

  if (!is.null(file)) {
    # Read from file
    if (!file.exists(file)) {
      stop("File not found: ", file)
    }

    # Detect file format
    first_line <- readLines(file, n = 1)

    # Check if it's tab-separated
    if (grepl("\t", first_line)) {
      # Tab-separated format
      gene_coords <- read.table(file, header = FALSE, sep = "\t",
                                stringsAsFactors = FALSE, quote = "")

      # Handle different column structures
      if (ncol(gene_coords) == 4) {
        # Standard format: gene, chr, start, end
        names(gene_coords) <- c("gene", "chr", "start", "end")
      } else if (ncol(gene_coords) >= 4) {
        # May have extra columns
        names(gene_coords)[1:4] <- c("gene", "chr", "start", "end")
        gene_coords <- gene_coords[, 1:4]
      } else {
        stop("Gene coordinate file must have at least 4 columns: gene, chr, start, end")
      }
    } else {
      # Try CSV format
      gene_coords <- read.csv(file, stringsAsFactors = FALSE)

      # Standardize column names
      names(gene_coords) <- tolower(names(gene_coords))

      # Check for required columns
      required <- c("gene", "chr", "start", "end")
      if (!all(required %in% names(gene_coords))) {
        # Try alternative names
        alt_names <- list(
          gene = c("gene", "symbol", "gene_symbol", "gene_name", "geneid"),
          chr = c("chr", "chrom", "chromosome"),
          start = c("start", "start_position", "txstart"),
          end = c("end", "end_position", "txend")
        )

        for (req in required) {
          if (!req %in% names(gene_coords)) {
            for (alt in alt_names[[req]]) {
              if (alt %in% names(gene_coords)) {
                names(gene_coords)[names(gene_coords) == alt] <- req
                break
              }
            }
          }
        }
      }

      # Verify we have required columns
      if (!all(required %in% names(gene_coords))) {
        stop("Could not find required columns: gene, chr, start, end")
      }

      gene_coords <- gene_coords[, required]
    }

    # Standardize chromosome names
    gene_coords$chr <- standardize_chr(gene_coords$chr)

    # Ensure numeric coordinates
    gene_coords$start <- as.integer(gene_coords$start)
    gene_coords$end <- as.integer(gene_coords$end)

    # Remove duplicates
    gene_coords <- gene_coords[!duplicated(gene_coords$gene), ]

    return(gene_coords)
  }

  # If genes provided without file, would need built-in annotation
  # For now, return empty with warning
  warning("Built-in gene lookup not yet implemented. Please provide a gene coordinate file.")
  return(data.frame(
    gene = character(),
    chr = character(),
    start = integer(),
    end = integer(),
    stringsAsFactors = FALSE
  ))
}

#' Map Genes to Probe Regions
#'
#' Assigns panel genes to CNV probe regions based on genomic overlap.
#'
#' @param gene_coords Gene coordinate data.frame from load_gene_coordinates().
#' @param probes A spatialCNV_probes object from probe design functions.
#' @param overlap_type Character. How to handle genes spanning probe boundaries:
#'   "any" (any overlap), "within" (gene fully within probe), "midpoint" (gene midpoint in probe).
#'   Default "any".
#'
#' @return Updated spatialCNV_probes object with added columns:
#'   genes (list column of gene symbols), n_genes (count)
#'
#' @export
#' @examples
#' \dontrun{
#' gene_coords <- load_gene_coordinates("gene_order.txt")
#' probes <- create_pancancer_probes("breast")
#' probes <- map_genes_to_probes(gene_coords, probes)
#' }
map_genes_to_probes <- function(gene_coords,
                                 probes,
                                 overlap_type = "any") {

  if (!inherits(probes, "spatialCNV_probes")) {
    warning("probes is not a spatialCNV_probes object, converting...")
    class(probes) <- c("spatialCNV_probes", "data.frame")
  }

  # Standardize chromosome names
  gene_coords$chr <- standardize_chr(gene_coords$chr)
  probes$chr <- standardize_chr(probes$chr)

  # Initialize gene list column
  probes$genes <- vector("list", nrow(probes))
  probes$n_genes <- 0L

  for (i in seq_len(nrow(probes))) {
    probe_chr <- probes$chr[i]
    probe_start <- probes$start[i]
    probe_end <- probes$end[i]

    # Get genes on this chromosome
    chr_genes <- gene_coords[gene_coords$chr == probe_chr, ]

    if (nrow(chr_genes) == 0) {
      probes$genes[[i]] <- character(0)
      next
    }

    # Find overlapping genes based on overlap_type
    if (overlap_type == "within") {
      # Gene must be fully within probe
      matching <- chr_genes$start >= probe_start & chr_genes$end <= probe_end
    } else if (overlap_type == "midpoint") {
      # Gene midpoint must be within probe
      gene_midpoint <- (chr_genes$start + chr_genes$end) / 2
      matching <- gene_midpoint >= probe_start & gene_midpoint <= probe_end
    } else {
      # "any" - any overlap
      matching <- chr_genes$start <= probe_end & chr_genes$end >= probe_start
    }

    matched_genes <- chr_genes$gene[matching]
    probes$genes[[i]] <- matched_genes
    probes$n_genes[i] <- length(matched_genes)
  }

  # Warn about probes with no genes
  no_genes <- probes$n_genes == 0
  if (any(no_genes)) {
    warning(sprintf("%d probe(s) have no genes mapped: %s",
                    sum(no_genes),
                    paste(probes$probe_id[no_genes], collapse = ", ")))
  }

  # Summary
  message(sprintf("Mapped %d genes to %d probes",
                  sum(probes$n_genes),
                  sum(probes$n_genes > 0)))

  probes
}

#' Get Gene List for a Probe
#'
#' Extracts the gene list for a specific probe.
#'
#' @param probes A spatialCNV_probes object with gene mappings.
#' @param probe_id Character. The probe ID to get genes for.
#'
#' @return Character vector of gene symbols
#'
#' @export
#' @examples
#' \dontrun{
#' genes <- get_probe_genes(probes, "11q13_gain")
#' }
get_probe_genes <- function(probes, probe_id) {
  if (!"genes" %in% names(probes)) {
    stop("Probes do not have gene mappings. Run map_genes_to_probes() first.")
  }

  idx <- which(probes$probe_id == probe_id)
  if (length(idx) == 0) {
    stop("Probe not found: ", probe_id)
  }

  probes$genes[[idx[1]]]
}

#' Filter Probes by Gene Count
#'
#' Removes probes that don't have enough genes for reliable scoring.
#'
#' @param probes A spatialCNV_probes object with gene mappings.
#' @param min_genes Minimum number of genes required. Default 3.
#'
#' @return Filtered spatialCNV_probes object
#'
#' @export
filter_probes_by_genes <- function(probes, min_genes = 3) {
  if (!"n_genes" %in% names(probes)) {
    stop("Probes do not have gene counts. Run map_genes_to_probes() first.")
  }

  n_before <- nrow(probes)
  probes <- probes[probes$n_genes >= min_genes, ]
  n_after <- nrow(probes)

  if (n_before > n_after) {
    message(sprintf("Filtered out %d probes with < %d genes (%d remaining)",
                    n_before - n_after, min_genes, n_after))
  }

  probes
}

#' Get Probe Summary Statistics
#'
#' Summarizes gene mappings for all probes.
#'
#' @param probes A spatialCNV_probes object with gene mappings.
#'
#' @return Data.frame with probe statistics
#'
#' @export
get_probe_summary <- function(probes) {
  if (!"genes" %in% names(probes)) {
    stop("Probes do not have gene mappings. Run map_genes_to_probes() first.")
  }

  data.frame(
    probe_id = probes$probe_id,
    chr = probes$chr,
    start_mb = round(probes$start / 1e6, 1),
    end_mb = round(probes$end / 1e6, 1),
    size_mb = round((probes$end - probes$start) / 1e6, 1),
    event_type = probes$event_type,
    n_genes = probes$n_genes,
    genes_preview = sapply(probes$genes, function(g) {
      if (length(g) == 0) return("")
      if (length(g) <= 3) return(paste(g, collapse = ", "))
      paste(c(head(g, 3), "..."), collapse = ", ")
    }),
    stringsAsFactors = FALSE
  )
}

#' Print All Probe Genes
#'
#' Prints a formatted list of all genes in each probe.
#'
#' @param probes A spatialCNV_probes object with gene mappings.
#' @param return_df Logical. Return as data.frame instead of printing? Default FALSE.
#'
#' @return If return_df = TRUE, returns a data.frame with probe_id and gene columns.
#'   Otherwise prints to console and returns invisibly.
#'
#' @export
#' @examples
#' \dontrun{
#' print_probe_genes(probes)
#' gene_df <- print_probe_genes(probes, return_df = TRUE)
#' }
print_probe_genes <- function(probes, return_df = FALSE) {
  if (!"genes" %in% names(probes)) {
    stop("Probes do not have gene mappings. Run map_genes_to_probes() first.")
  }

  if (return_df) {
    # Return as data.frame
    gene_list <- lapply(seq_len(nrow(probes)), function(i) {
      genes <- probes$genes[[i]]
      if (length(genes) == 0) return(NULL)
      data.frame(
        probe_id = probes$probe_id[i],
        event_type = probes$event_type[i],
        gene = genes,
        stringsAsFactors = FALSE
      )
    })
    return(do.call(rbind, gene_list))
  }

  # Print formatted output
  message("\n=== Probe Gene Mappings ===\n")
  for (i in seq_len(nrow(probes))) {
    probe_id <- probes$probe_id[i]
    event <- probes$event_type[i]
    chr <- probes$chr[i]
    genes <- probes$genes[[i]]

    message(sprintf("%s (%s, %s):", probe_id, event, chr))
    if (length(genes) == 0) {
      message("  No genes mapped")
    } else {
      message(sprintf("  %d genes: %s", length(genes), paste(genes, collapse = ", ")))
    }
    message("")
  }

  invisible(probes)
}

#' Create Patient D Probes
#'
#' Convenience function to create the standard Patient D probe set
#' as defined in the original analysis.
#'
#' @param gene_coords Gene coordinate data.frame. If NULL, loads from default location.
#'
#' @return A spatialCNV_probes object with Patient D probes
#'
#' @export
#' @examples
#' probes <- create_patient_d_probes()
create_patient_d_probes <- function(gene_coords = NULL) {

  # Define Patient D probes based on genetic report + literature
  probes_def <- data.frame(
    probe_id = c(
      # GAIN probes
      "11q13_gain", "7q34_gain", "2q34_gain", "17q22_23_gain", "1q_gain", "8q_gain",
      # LOSS probes
      "22q12_loss", "9p21_loss", "17p13_loss", "11q24_loss",
      "12p13_loss", "3p25_loss", "14q24_loss", "16q_loss", "8p_loss"
    ),
    chr = c(
      # GAIN
      "chr11", "chr7", "chr2", "chr17", "chr1", "chr8",
      # LOSS
      "chr22", "chr9", "chr17", "chr11", "chr12", "chr3", "chr14", "chr16", "chr8"
    ),
    start = c(
      # GAIN
      69000000, 140000000, 211000000, 58000000, 142000000, 127000000,
      # LOSS
      28000000, 20000000, 0, 125000000, 0, 0, 65000000, 46000000, 0
    ),
    end = c(
      # GAIN
      77000000, 145000000, 215000000, 75000000, 250000000, 145000000,
      # LOSS
      32000000, 25000000, 15000000, 135000000, 15000000, 15000000, 75000000, 90000000, 45000000
    ),
    event_type = c(
      rep("GAIN", 6),
      rep("LOSS", 9)
    ),
    source_genes = c(
      # GAIN
      "CCND1;RSF1;PAK1", "BRAF", "ERBB4", "RNF43;PPM1D;BRIP1", "S100A8;S100A9;MDM4", "MYC",
      # LOSS
      "CHEK2", "CDKN2A;CDKN2B", "TP53", "CHEK1", "CDKN1B", "FANCD2;VHL", "RAD51B", "CDH1", ""
    ),
    cytoband = c(
      "11q13", "7q34", "2q34", "17q22-23", "1q", "8q24",
      "22q12", "9p21", "17p13", "11q24", "12p13", "3p25", "14q24", "16q", "8p"
    ),
    stringsAsFactors = FALSE
  )

  class(probes_def) <- c("spatialCNV_probes", "data.frame")

  # Map genes if gene_coords provided
  if (!is.null(gene_coords)) {
    probes_def <- map_genes_to_probes(gene_coords, probes_def)
  }

  probes_def
}
