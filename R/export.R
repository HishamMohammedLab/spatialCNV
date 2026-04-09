#' Export Module for spatialCNV
#'
#' Functions to export CNV results in various formats for downstream analysis
#' and genome browser visualization.
#'
#' @name export
#' @importFrom utils write.csv write.table
NULL

#' Export CNV Data to Multiple Formats
#'
#' Exports CNV results to CSV, BED, BedGraph, and SEG formats for genome
#' browser visualization and downstream analysis.
#'
#' @param scores A spatialCNV_scores object.
#' @param classification Optional spatialCNV_classification object.
#' @param output_dir Directory for output files.
#' @param prefix File name prefix. Default "spatialCNV".
#' @param formats Character vector of formats to export. Default all:
#'   c("csv", "bed", "bedgraph", "seg", "summary").
#' @param sample_name Sample name for SEG format. Default uses prefix.
#'
#' @return Invisibly returns list of file paths created.
#'
#' @details
#' Output formats:
#' - **CSV**: Full cell x probe score matrix with metadata
#' - **BED**: Probe regions (chr, start, end, name, score)
#' - **BedGraph**: Per-probe mean z-score as continuous track
#' - **SEG**: IGV-compatible segmentation format
#' - **Summary**: Per-probe statistics table
#'
#' @export
#' @examples
#' \dontrun{
#' export_cnv_data(scores, classification,
#'                 output_dir = "results/",
#'                 prefix = "PatientD_Bx3")
#' }
export_cnv_data <- function(scores,
                             classification = NULL,
                             output_dir,
                             prefix = "spatialCNV",
                             formats = c("csv", "bed", "bedgraph", "seg", "summary"),
                             sample_name = NULL) {

  if (!inherits(scores, "spatialCNV_scores")) {
    stop("scores must be a spatialCNV_scores object")
  }

  # Create output directory if needed
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
    message(sprintf("Created output directory: %s", output_dir))
  }

  if (is.null(sample_name)) {
    sample_name <- prefix
  }

  created_files <- list()

  # Calculate per-probe mean z-scores for cancer cells
  is_cancer <- !scores$metadata$is_reference
  probe_means <- colMeans(scores$scores[is_cancer, , drop = FALSE], na.rm = TRUE)

  # 1. Export CSV - Full score matrix with metadata
  if ("csv" %in% formats) {
    csv_file <- file.path(output_dir, paste0(prefix, "_scores.csv"))

    # Build output data frame
    score_df <- as.data.frame(scores$scores)
    score_df$cell_id <- rownames(scores$scores)
    score_df$is_reference <- scores$metadata$is_reference
    score_df$cell_type <- scores$metadata$cell_type

    if (!is.null(classification)) {
      score_df$cnv_class <- as.character(classification$labels[rownames(scores$scores)])
      score_df$cnv_confidence <- classification$confidence[rownames(scores$scores)]
      score_df$cnv_burden <- classification$cnv_burden[rownames(scores$scores)]
    }

    # Reorder columns
    meta_cols <- c("cell_id", "cell_type", "is_reference")
    if (!is.null(classification)) {
      meta_cols <- c(meta_cols, "cnv_class", "cnv_confidence", "cnv_burden")
    }
    probe_cols <- colnames(scores$scores)
    score_df <- score_df[, c(meta_cols, probe_cols)]

    write.csv(score_df, csv_file, row.names = FALSE)
    message(sprintf("Exported CSV: %s (%d cells x %d probes)",
                    csv_file, nrow(score_df), length(probe_cols)))
    created_files$csv <- csv_file
  }

  # 2. Export BED - Probe regions
  if ("bed" %in% formats) {
    bed_file <- file.path(output_dir, paste0(prefix, "_probes.bed"))
    write_bed(scores$probes, probe_means, bed_file)
    message(sprintf("Exported BED: %s", bed_file))
    created_files$bed <- bed_file
  }

  # 3. Export BedGraph - Continuous signal track
  if ("bedgraph" %in% formats) {
    bedgraph_file <- file.path(output_dir, paste0(prefix, "_signal.bedGraph"))
    write_bedgraph(scores$probes, probe_means, bedgraph_file)
    message(sprintf("Exported BedGraph: %s", bedgraph_file))
    created_files$bedgraph <- bedgraph_file
  }

  # 4. Export SEG - IGV segmentation format
  if ("seg" %in% formats) {
    seg_file <- file.path(output_dir, paste0(prefix, ".seg"))
    write_seg(scores$probes, probe_means, sample_name, seg_file)
    message(sprintf("Exported SEG: %s", seg_file))
    created_files$seg <- seg_file
  }

  # 5. Export Summary - Probe statistics
  if ("summary" %in% formats) {
    summary_file <- file.path(output_dir, paste0(prefix, "_probe_stats.csv"))

    summary_df <- data.frame(
      probe_id = scores$probes$probe_id,
      chr = scores$probes$chr,
      start = scores$probes$start,
      end = scores$probes$end,
      size_kb = round((scores$probes$end - scores$probes$start) / 1000, 1),
      event_type = scores$probes$event_type,
      n_genes = scores$probes$n_genes,
      mean_cancer = round(probe_means, 4),
      mean_reference = round(colMeans(scores$scores[!is_cancer, , drop = FALSE], na.rm = TRUE), 4),
      stringsAsFactors = FALSE
    )

    # Add effect size
    summary_df$effect_size <- summary_df$mean_cancer - summary_df$mean_reference

    # Order by chromosome and position
    chr_order <- c(paste0("chr", 1:22), "chrX", "chrY")
    summary_df$chr_num <- match(summary_df$chr, chr_order)
    summary_df <- summary_df[order(summary_df$chr_num, summary_df$start), ]
    summary_df$chr_num <- NULL

    write.csv(summary_df, summary_file, row.names = FALSE)
    message(sprintf("Exported Summary: %s", summary_file))
    created_files$summary <- summary_file
  }

  message(sprintf("\nExport complete: %d files created in %s", length(created_files), output_dir))

  invisible(created_files)
}

#' Add spatialCNV Results to Seurat Object
#'
#' Adds CNV scores, burden, and classification to Seurat object metadata
#' for downstream integration and visualization.
#'
#' @param seurat_obj A Seurat object.
#' @param scores A spatialCNV_scores object.
#' @param classification Optional spatialCNV_classification object.
#' @param prefix Prefix for new metadata columns. Default "CNV_".
#' @param add_probe_scores Logical. Add individual probe scores? Default FALSE.
#'
#' @return Updated Seurat object with new metadata columns:
#'   - CNV_burden: Composite CNV score
#'   - CNV_class: Classification label (if provided)
#'   - CNV_confidence: Classification confidence (if provided)
#'   - CNV_<probe_id>: Individual probe scores (if add_probe_scores = TRUE)
#'
#' @export
#' @examples
#' \dontrun{
#' seurat_obj <- export_seurat(seurat_obj, scores, classification)
#' }
export_seurat <- function(seurat_obj,
                           scores,
                           classification = NULL,
                           prefix = "CNV_",
                           add_probe_scores = FALSE) {

  if (!inherits(scores, "spatialCNV_scores")) {
    stop("scores must be a spatialCNV_scores object")
  }

  cell_ids <- colnames(seurat_obj)
  n_matched <- sum(cell_ids %in% rownames(scores$scores))

  if (n_matched == 0) {
    stop("No matching cells between Seurat object and scores")
  }

  message(sprintf("Adding spatialCNV results to %d / %d cells", n_matched, length(cell_ids)))

  # Compute CNV burden if not in classification
  if (!is.null(classification)) {
    burden <- classification$cnv_burden
  } else {
    burden <- compute_cnv_burden(scores)
  }

  # Add burden
  seurat_obj@meta.data[[paste0(prefix, "burden")]] <- burden[cell_ids]

  # Add classification if provided
  if (!is.null(classification)) {
    seurat_obj@meta.data[[paste0(prefix, "class")]] <-
      as.character(classification$labels[cell_ids])
    seurat_obj@meta.data[[paste0(prefix, "confidence")]] <-
      classification$confidence[cell_ids]
  }

  # Add individual probe scores if requested
  if (add_probe_scores) {
    for (probe_id in colnames(scores$scores)) {
      col_name <- paste0(prefix, probe_id)
      seurat_obj@meta.data[[col_name]] <- scores$scores[cell_ids, probe_id]
    }
    message(sprintf("Added %d probe score columns", ncol(scores$scores)))
  }

  # Summary
  n_cols <- 1  # burden
  if (!is.null(classification)) n_cols <- n_cols + 2  # class, confidence
  if (add_probe_scores) n_cols <- n_cols + ncol(scores$scores)
  message(sprintf("Added %d new metadata columns with prefix '%s'", n_cols, prefix))

  seurat_obj
}

#' Write BED File
#'
#' Internal helper to write BED format file with probe regions and scores.
#'
#' @param probes spatialCNV_probes object
#' @param scores Per-probe mean scores (named vector)
#' @param file Output file path
#'
#' @keywords internal
write_bed <- function(probes, scores, file) {

  # BED format: chr, start, end, name, score, strand
  # Score in BED is 0-1000, we'll scale our z-scores
  scaled_scores <- pmin(pmax(scores * 100 + 500, 0), 1000)

  bed_df <- data.frame(
    chr = probes$chr,
    start = probes$start,
    end = probes$end,
    name = probes$probe_id,
    score = round(scaled_scores[probes$probe_id]),
    strand = ".",
    stringsAsFactors = FALSE
  )

  # Order by chromosome and position
  chr_order <- c(paste0("chr", 1:22), "chrX", "chrY")
  bed_df$chr_num <- match(bed_df$chr, chr_order)
  bed_df <- bed_df[order(bed_df$chr_num, bed_df$start), ]
  bed_df$chr_num <- NULL

  write.table(bed_df, file, sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = FALSE)
}

#' Write BedGraph File
#'
#' Internal helper to write BedGraph format file for genome browser visualization.
#'
#' @param probes spatialCNV_probes object
#' @param scores Per-probe mean scores (named vector)
#' @param file Output file path
#'
#' @keywords internal
write_bedgraph <- function(probes, scores, file) {

  # BedGraph format: chr, start, end, value
  bedgraph_df <- data.frame(
    chr = probes$chr,
    start = probes$start,
    end = probes$end,
    value = round(scores[probes$probe_id], 4),
    stringsAsFactors = FALSE
  )

  # Order by chromosome and position
  chr_order <- c(paste0("chr", 1:22), "chrX", "chrY")
  bedgraph_df$chr_num <- match(bedgraph_df$chr, chr_order)
  bedgraph_df <- bedgraph_df[order(bedgraph_df$chr_num, bedgraph_df$start), ]
  bedgraph_df$chr_num <- NULL

  # Write with track header
  header <- 'track type=bedGraph name="spatialCNV" description="CNV probe scores" visibility=full color=0,0,255 altColor=255,0,0 graphType=bar'

  writeLines(header, file)
  write.table(bedgraph_df, file, sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = FALSE, append = TRUE)
}

#' Write SEG File
#'
#' Internal helper to write IGV-compatible SEG file for segmentation visualization.
#'
#' @param probes spatialCNV_probes object
#' @param scores Per-probe mean scores (named vector)
#' @param sample_name Sample identifier
#' @param file Output file path
#'
#' @keywords internal
write_seg <- function(probes, scores, sample_name, file) {

  # SEG format: Sample, Chromosome, Start, End, Num_Markers, Seg.Mean
  seg_df <- data.frame(
    Sample = sample_name,
    Chromosome = gsub("chr", "", probes$chr),
    Start = probes$start,
    End = probes$end,
    Num_Markers = probes$n_genes,
    Seg.Mean = round(scores[probes$probe_id], 4),
    stringsAsFactors = FALSE
  )

  # Order by chromosome and position
  chr_order <- c(as.character(1:22), "X", "Y")
  seg_df$chr_num <- match(seg_df$Chromosome, chr_order)
  seg_df <- seg_df[order(seg_df$chr_num, seg_df$Start), ]
  seg_df$chr_num <- NULL

  write.table(seg_df, file, sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = TRUE)
}

#' Export Classification Results to CSV
#'
#' Convenience function to export just the classification results.
#'
#' @param classification A spatialCNV_classification object.
#' @param file Output CSV file path.
#'
#' @return Invisibly returns the file path.
#'
#' @export
export_classification <- function(classification, file) {

  if (!inherits(classification, "spatialCNV_classification")) {
    stop("classification must be a spatialCNV_classification object")
  }

  out_df <- data.frame(
    cell_id = names(classification$labels),
    cnv_class = as.character(classification$labels),
    cnv_burden = classification$cnv_burden,
    confidence = classification$confidence,
    stringsAsFactors = FALSE
  )

  write.csv(out_df, file, row.names = FALSE)
  message(sprintf("Exported classification for %d cells to: %s", nrow(out_df), file))

  invisible(file)
}

#' Export Cell Type Statistics
#'
#' Exports per-cell-type CNV statistics for each probe.
#'
#' @param scores A spatialCNV_scores object.
#' @param file Output CSV file path.
#'
#' @return Invisibly returns the file path.
#'
#' @export
export_celltype_stats <- function(scores, file) {

  if (!inherits(scores, "spatialCNV_scores")) {
    stop("scores must be a spatialCNV_scores object")
  }

  # Get cell types
  cell_types <- unique(scores$metadata$cell_type)
  probe_ids <- colnames(scores$scores)

  # Calculate per-cell-type statistics for each probe
  stats_list <- list()

  for (ct in cell_types) {
    ct_idx <- scores$metadata$cell_type == ct
    ct_scores <- scores$scores[ct_idx, , drop = FALSE]

    for (probe in probe_ids) {
      stats_list[[length(stats_list) + 1]] <- data.frame(
        cell_type = ct,
        probe_id = probe,
        n_cells = sum(ct_idx),
        mean_score = round(mean(ct_scores[, probe], na.rm = TRUE), 4),
        sd_score = round(sd(ct_scores[, probe], na.rm = TRUE), 4),
        median_score = round(median(ct_scores[, probe], na.rm = TRUE), 4),
        stringsAsFactors = FALSE
      )
    }
  }

  stats_df <- do.call(rbind, stats_list)

  write.csv(stats_df, file, row.names = FALSE)
  message(sprintf("Exported cell type stats for %d types x %d probes to: %s",
                  length(cell_types), length(probe_ids), file))

  invisible(file)
}
