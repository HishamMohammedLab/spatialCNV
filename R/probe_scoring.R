#' Probe Scoring Module for spatialCNV
#'
#' Functions to score CNV probes per cell using z-score normalization
#' against a diploid reference population.
#'
#' @name probe_scoring
#' @importFrom stats sd wilcox.test p.adjust
NULL

#' Score CNV Probes Per Cell
#'
#' Calculates z-score normalized CNV probe scores for each cell, using
#' non-cancer cells as the diploid reference population.
#'
#' @param seurat_obj A Seurat object with normalized expression data.
#' @param probes A spatialCNV_probes object with gene mappings (from map_genes_to_probes).
#' @param reference_group Character vector of cell type labels to use as diploid reference.
#' @param group_col Column name in metadata containing cell type labels. Default "cell_type".
#' @param assay Which assay to use. Default "RNA".
#' @param layer Which layer/slot to use. Default "data" (log-normalized).
#' @param weighted Logical. Use distance-weighted scoring? Default FALSE.
#' @param focal_genes Character vector of focal genes for weighted scoring.
#' @param min_sd Minimum SD for z-normalization to avoid division by near-zero. Default 0.01.
#' @param min_genes Minimum genes required per probe. Probes with fewer genes are skipped. Default 1.
#'
#' @return A spatialCNV_scores S3 object containing:
#'   - scores: Matrix (cells x probes) of z-scores
#'   - probes: The input probes object
#'   - metadata: Cell metadata (cell_id, is_reference, cell_type)
#'   - params: Parameters used for scoring
#'
#' @export
#' @examples
#' \dontrun{
#' # Load Seurat object and create probes
#' probes <- create_pancancer_probes("breast")
#' probes <- map_genes_to_probes(gene_coords, probes)
#'
#' # Score with fibroblasts and immune cells as reference
#' scores <- score_probes(seurat_obj, probes,
#'                        reference_group = c("Fibroblast", "Immune"),
#'                        group_col = "Lineage")
#' }
score_probes <- function(seurat_obj,
                          probes,
                          reference_group,
                          group_col = "cell_type",
                          assay = "RNA",
                          layer = "data",
                          weighted = FALSE,
                          focal_genes = NULL,
                          min_sd = 0.01,
                          min_genes = 1) {

  # Validate inputs
  if (!inherits(probes, "spatialCNV_probes")) {
    stop("probes must be a spatialCNV_probes object")
  }

  if (!"genes" %in% names(probes)) {
    stop("probes must have gene mappings. Run map_genes_to_probes() first.")
  }

  # Check group_col exists in metadata
  if (!group_col %in% names(seurat_obj@meta.data)) {
    stop("group_col '", group_col, "' not found in Seurat metadata. ",
         "Available columns: ", paste(head(names(seurat_obj@meta.data), 10), collapse = ", "))
  }

  # Get cell metadata
  cell_types <- seurat_obj@meta.data[[group_col]]
  cell_ids <- colnames(seurat_obj)

  # Identify reference cells
  is_reference <- cell_types %in% reference_group
  if (sum(is_reference) == 0) {
    stop("No cells found in reference_group. Check group_col and reference_group values.\n",
         "Available cell types: ", paste(unique(cell_types), collapse = ", "))
  }

  message(sprintf("Reference cells: %d / %d (%.1f%%)",
                  sum(is_reference), length(is_reference),
                  100 * sum(is_reference) / length(is_reference)))

  # Get expression matrix
  expr_mat <- get_expression(seurat_obj, genes = NULL, assay = assay, layer = layer)

  # Filter probes with enough genes
  valid_probes <- probes$n_genes >= min_genes
  if (sum(valid_probes) == 0) {
    stop("No probes have >= ", min_genes, " genes. Check gene mappings.")
  }
  if (sum(!valid_probes) > 0) {
    message(sprintf("Skipping %d probes with < %d genes",
                    sum(!valid_probes), min_genes))
  }

  probes_to_score <- probes[valid_probes, ]

  # Initialize score matrix
  n_cells <- ncol(expr_mat)
  n_probes <- nrow(probes_to_score)
  score_matrix <- matrix(NA_real_, nrow = n_cells, ncol = n_probes)
  rownames(score_matrix) <- cell_ids
  colnames(score_matrix) <- probes_to_score$probe_id

  # Score each probe
  for (i in seq_len(n_probes)) {
    probe_id <- probes_to_score$probe_id[i]
    probe_genes <- probes_to_score$genes[[i]]
    event_type <- probes_to_score$event_type[i]

    # Get genes that exist in expression matrix
    genes_found <- intersect(probe_genes, rownames(expr_mat))

    if (length(genes_found) == 0) {
      warning(sprintf("Probe %s: no genes found in expression matrix", probe_id))
      next
    }

    # Extract expression for probe genes
    if (length(genes_found) == 1) {
      probe_expr <- as.numeric(expr_mat[genes_found, ])
    } else {
      # Calculate mean expression across genes per cell
      if (weighted && !is.null(focal_genes)) {
        # Distance-weighted scoring
        probe_expr <- weighted_probe_expression(
          expr_mat[genes_found, , drop = FALSE],
          genes_found,
          focal_genes,
          probes_to_score[i, ]
        )
      } else {
        # Simple mean
        probe_expr <- colMeans(expr_mat[genes_found, , drop = FALSE])
      }
    }

    # Z-score normalize against reference population
    ref_expr <- probe_expr[is_reference]
    ref_mean <- mean(ref_expr, na.rm = TRUE)
    ref_sd <- sd(ref_expr, na.rm = TRUE)

    # Apply minimum SD floor
    ref_sd <- max(ref_sd, min_sd)

    # Calculate z-scores
    z_scores <- (probe_expr - ref_mean) / ref_sd

    # Invert for LOSS probes (so positive = CNV-consistent)
    if (event_type == "LOSS") {
      z_scores <- -z_scores
    }

    score_matrix[, i] <- z_scores
  }

  # Create metadata
  metadata <- data.frame(
    cell_id = cell_ids,
    cell_type = cell_types,
    is_reference = is_reference,
    stringsAsFactors = FALSE
  )

  # Create output object
  result <- list(
    scores = score_matrix,
    probes = probes_to_score,
    metadata = metadata,
    params = list(
      reference_group = reference_group,
      group_col = group_col,
      assay = assay,
      layer = layer,
      weighted = weighted,
      min_sd = min_sd,
      min_genes = min_genes
    )
  )

  class(result) <- c("spatialCNV_scores", "list")

  message(sprintf("Scored %d probes across %d cells", n_probes, n_cells))

  result
}

#' Weighted Probe Expression
#'
#' Internal function to calculate distance-weighted expression for a probe.
#' Genes closer to focal genes get higher weight.
#'
#' @param expr_mat Expression matrix (genes x cells)
#' @param genes Gene names
#' @param focal_genes Focal gene names
#' @param probe Probe data (single row)
#' @return Numeric vector of weighted expression per cell
#' @keywords internal
weighted_probe_expression <- function(expr_mat, genes, focal_genes, probe) {
  # Simple implementation: genes matching focal_genes get weight 1.0,

  # others get weight 0.5
  # TODO: Implement proper distance-based weighting

  weights <- rep(0.5, length(genes))
  weights[genes %in% focal_genes] <- 1.0

  # Normalize weights
  weights <- weights / sum(weights)

  # Weighted mean per cell
  as.numeric(t(weights) %*% as.matrix(expr_mat))
}

#' Compute Probe-Level Statistics
#'
#' Calculates statistical comparisons between cancer and reference cells
#' for each probe.
#'
#' @param scores A spatialCNV_scores object.
#' @param cancer_group Character vector of cancer cell type labels.
#' @param group_col Column name for cell type. Default uses the one from scoring.
#'
#' @return Data.frame with per-probe statistics:
#'   probe_id, event_type, n_genes, mean_cancer, mean_reference, effect_size,
#'   p_value, p_adj, direction_consistent, validated
#'
#' @export
#' @examples
#' \dontrun{
#' stats <- compute_probe_stats(scores, cancer_group = "Cancer")
#' }
compute_probe_stats <- function(scores,
                                 cancer_group = "Cancer",
                                 group_col = NULL) {

  if (!inherits(scores, "spatialCNV_scores")) {
    stop("scores must be a spatialCNV_scores object")
  }

  if (is.null(group_col)) {
    group_col <- scores$params$group_col
  }

  # Identify cancer and reference cells
  cell_types <- scores$metadata$cell_type
  is_cancer <- cell_types %in% cancer_group
  is_reference <- scores$metadata$is_reference

  if (sum(is_cancer) == 0) {
    stop("No cells found in cancer_group: ", paste(cancer_group, collapse = ", "))
  }

  n_probes <- ncol(scores$scores)
  stats_list <- vector("list", n_probes)

  for (i in seq_len(n_probes)) {
    probe_id <- colnames(scores$scores)[i]
    probe_scores <- scores$scores[, i]

    cancer_scores <- probe_scores[is_cancer]
    ref_scores <- probe_scores[is_reference]

    # Basic statistics
    mean_cancer <- mean(cancer_scores, na.rm = TRUE)
    mean_ref <- mean(ref_scores, na.rm = TRUE)
    sd_cancer <- sd(cancer_scores, na.rm = TRUE)
    sd_ref <- sd(ref_scores, na.rm = TRUE)

    # Effect size (difference in means)
    effect_size <- mean_cancer - mean_ref

    # Wilcoxon test
    if (length(cancer_scores) >= 3 && length(ref_scores) >= 3) {
      test_result <- tryCatch({
        wilcox.test(cancer_scores, ref_scores, alternative = "two.sided")
      }, error = function(e) {
        list(p.value = NA)
      })
      p_value <- test_result$p.value
    } else {
      p_value <- NA
    }

    # Get event type
    probe_idx <- which(scores$probes$probe_id == probe_id)
    event_type <- scores$probes$event_type[probe_idx]
    n_genes <- scores$probes$n_genes[probe_idx]

    # Direction consistency check
    # For GAIN/LOSS probes, positive effect means CNV-consistent
    # (LOSS scores were already inverted during scoring)
    direction_consistent <- effect_size > 0

    stats_list[[i]] <- data.frame(
      probe_id = probe_id,
      event_type = event_type,
      n_genes = n_genes,
      n_cancer = sum(is_cancer),
      n_reference = sum(is_reference),
      mean_cancer = round(mean_cancer, 4),
      mean_reference = round(mean_ref, 4),
      sd_cancer = round(sd_cancer, 4),
      sd_reference = round(sd_ref, 4),
      effect_size = round(effect_size, 4),
      p_value = p_value,
      direction_consistent = direction_consistent,
      stringsAsFactors = FALSE
    )
  }

  stats_df <- do.call(rbind, stats_list)

  # Multiple testing correction
  stats_df$p_adj <- p.adjust(stats_df$p_value, method = "bonferroni")

  # Validation flag: significant, correct direction, decent effect size
  stats_df$validated <- with(stats_df,
    !is.na(p_adj) &
    p_adj < 0.05 &
    direction_consistent &
    effect_size > 0.3
  )

  # Sort by effect size
  stats_df <- stats_df[order(-stats_df$effect_size), ]
  rownames(stats_df) <- NULL

  stats_df
}

#' Compute Gene-Level Log2 Fold Change
#'
#' Calculates log2 fold change for each gene between cancer and reference cells.
#' Used for genome-wide visualization.
#'
#' @param seurat_obj A Seurat object.
#' @param cancer_cells Character vector of cancer cell IDs.
#' @param reference_cells Character vector of reference cell IDs.
#' @param gene_coords Gene coordinate data.frame with columns: gene, chr, start, end.
#' @param assay Which assay. Default "RNA".
#' @param layer Which layer. Default "data".
#' @param pseudocount Numeric. Pseudocount for log2FC. Default 0.01.
#'
#' @return Data.frame with columns: gene, chr, start, end, log2fc, mean_cancer, mean_reference
#'   Sorted by genomic position.
#'
#' @export
#' @examples
#' \dontrun{
#' cancer_cells <- scores$metadata$cell_id[!scores$metadata$is_reference]
#' ref_cells <- scores$metadata$cell_id[scores$metadata$is_reference]
#' log2fc <- compute_log2fc(seurat_obj, cancer_cells, ref_cells, gene_coords)
#' }
compute_log2fc <- function(seurat_obj,
                            cancer_cells,
                            reference_cells,
                            gene_coords,
                            assay = "RNA",
                            layer = "data",
                            pseudocount = 0.01) {

  # Get expression matrix
  expr_mat <- get_expression(seurat_obj, genes = NULL, assay = assay, layer = layer)

  # Validate cell IDs
  cancer_cells <- intersect(cancer_cells, colnames(expr_mat))
  reference_cells <- intersect(reference_cells, colnames(expr_mat))

  if (length(cancer_cells) == 0) stop("No cancer cells found in expression matrix")
  if (length(reference_cells) == 0) stop("No reference cells found in expression matrix")

  message(sprintf("Computing log2FC: %d cancer vs %d reference cells",
                  length(cancer_cells), length(reference_cells)))

  # Calculate mean expression per group
  cancer_mean <- rowMeans(expr_mat[, cancer_cells, drop = FALSE])
  ref_mean <- rowMeans(expr_mat[, reference_cells, drop = FALSE])

  # Calculate log2 fold change
  log2fc <- log2((cancer_mean + pseudocount) / (ref_mean + pseudocount))

  # Create result data frame
  result <- data.frame(
    gene = names(log2fc),
    log2fc = as.numeric(log2fc),
    mean_cancer = as.numeric(cancer_mean),
    mean_reference = as.numeric(ref_mean),
    stringsAsFactors = FALSE
  )

  # Merge with gene coordinates
  gene_coords$chr <- standardize_chr(gene_coords$chr)
  result <- merge(result, gene_coords, by = "gene", all.x = TRUE)

  # Remove genes without coordinates
  result <- result[!is.na(result$chr), ]

  # Sort by genomic position
  chr_order <- paste0("chr", c(1:22, "X", "Y"))
  result$chr <- factor(result$chr, levels = chr_order)
  result <- result[order(result$chr, result$start), ]
  result$chr <- as.character(result$chr)
  rownames(result) <- NULL

  # Reorder columns
  result <- result[, c("gene", "chr", "start", "end", "log2fc", "mean_cancer", "mean_reference")]

  result
}

#' Compute Per-Cell CNV Burden
#'
#' Calculates a composite CNV burden score per cell by aggregating across probes.
#'
#' @param scores A spatialCNV_scores object.
#' @param which_probes Which probes to include: "validated", "all", or character vector of probe_ids.
#'   Default "all".
#' @param method Aggregation method: "sum", "mean", or "max". Default "sum".
#' @param stats Optional probe stats from compute_probe_stats() for "validated" selection.
#'
#' @return Named numeric vector of per-cell CNV burden scores.
#'
#' @export
#' @examples
#' \dontrun{
#' burden <- compute_cnv_burden(scores, which_probes = "all", method = "sum")
#' }
compute_cnv_burden <- function(scores,
                                which_probes = "all",
                                method = "sum",
                                stats = NULL) {

  if (!inherits(scores, "spatialCNV_scores")) {
    stop("scores must be a spatialCNV_scores object")
  }

  score_matrix <- scores$scores

  # Select probes
  if (is.character(which_probes) && length(which_probes) == 1) {
    if (which_probes == "all") {
      probe_idx <- seq_len(ncol(score_matrix))
    } else if (which_probes == "validated") {
      if (is.null(stats)) {
        stop("stats required for which_probes = 'validated'. Run compute_probe_stats() first.")
      }
      validated_probes <- stats$probe_id[stats$validated]
      probe_idx <- which(colnames(score_matrix) %in% validated_probes)
      if (length(probe_idx) == 0) {
        warning("No validated probes found. Using all probes.")
        probe_idx <- seq_len(ncol(score_matrix))
      }
    } else {
      # Single probe name
      probe_idx <- which(colnames(score_matrix) == which_probes)
    }
  } else {
    # Vector of probe names
    probe_idx <- which(colnames(score_matrix) %in% which_probes)
  }

  if (length(probe_idx) == 0) {
    stop("No matching probes found")
  }

  # Extract selected probes
  selected_scores <- score_matrix[, probe_idx, drop = FALSE]

  # Aggregate
  if (method == "sum") {
    burden <- rowSums(selected_scores, na.rm = TRUE)
  } else if (method == "mean") {
    burden <- rowMeans(selected_scores, na.rm = TRUE)
  } else if (method == "max") {
    burden <- apply(selected_scores, 1, max, na.rm = TRUE)
  } else {
    stop("Unknown method: ", method, ". Use 'sum', 'mean', or 'max'.")
  }

  names(burden) <- rownames(score_matrix)

  message(sprintf("CNV burden computed using %d probes (%s method)",
                  length(probe_idx), method))

  burden
}

#' Get Probe Scores for Specific Cells
#'
#' Extracts probe scores for a subset of cells.
#'
#' @param scores A spatialCNV_scores object.
#' @param cells Character vector of cell IDs to extract.
#' @param probes Character vector of probe IDs to extract. Default all.
#'
#' @return Matrix of scores (cells x probes)
#'
#' @export
get_cell_scores <- function(scores, cells, probes = NULL) {
  if (!inherits(scores, "spatialCNV_scores")) {
    stop("scores must be a spatialCNV_scores object")
  }

  # Match cells
  cell_idx <- match(cells, rownames(scores$scores))
  if (any(is.na(cell_idx))) {
    warning(sprintf("%d cells not found in scores", sum(is.na(cell_idx))))
    cell_idx <- cell_idx[!is.na(cell_idx)]
  }

  # Match probes
  if (is.null(probes)) {
    probe_idx <- seq_len(ncol(scores$scores))
  } else {
    probe_idx <- match(probes, colnames(scores$scores))
    probe_idx <- probe_idx[!is.na(probe_idx)]
  }

  scores$scores[cell_idx, probe_idx, drop = FALSE]
}

#' Print method for spatialCNV_scores
#' @param x A spatialCNV_scores object
#' @param ... Additional arguments (ignored)
#' @export
print.spatialCNV_scores <- function(x, ...) {
  cat("spatialCNV Scores\n")
  cat("=================\n")
  cat(sprintf("Cells: %d\n", nrow(x$scores)))
  cat(sprintf("Probes: %d\n", ncol(x$scores)))
  cat(sprintf("Reference cells: %d\n", sum(x$metadata$is_reference)))
  cat(sprintf("Non-reference cells: %d\n", sum(!x$metadata$is_reference)))

  # Score summary
  all_scores <- as.vector(x$scores)
  all_scores <- all_scores[!is.na(all_scores)]
  cat(sprintf("\nScore range: [%.2f, %.2f]\n", min(all_scores), max(all_scores)))
  cat(sprintf("Score mean: %.2f\n", mean(all_scores)))

  # Top probes by mean score in non-reference cells
  non_ref_idx <- which(!x$metadata$is_reference)
  if (length(non_ref_idx) > 0) {
    probe_means <- colMeans(x$scores[non_ref_idx, , drop = FALSE], na.rm = TRUE)
    top_probes <- head(sort(probe_means, decreasing = TRUE), 5)
    cat("\nTop probes (mean score in non-reference cells):\n")
    for (i in seq_along(top_probes)) {
      cat(sprintf("  %s: %.2f\n", names(top_probes)[i], top_probes[i]))
    }
  }

  invisible(x)
}

#' Summary method for spatialCNV_scores
#' @param object A spatialCNV_scores object
#' @param ... Additional arguments (ignored)
#' @export
summary.spatialCNV_scores <- function(object, ...) {
  cat("\nspatialCNV Scores Summary\n")
  cat("=========================\n\n")

  # Cell type distribution
  cat("Cell Type Distribution:\n")
  print(table(object$metadata$cell_type))

  cat("\nReference vs Non-Reference:\n")
  print(table(Reference = object$metadata$is_reference))

  # Per-probe summary
  cat("\nPer-Probe Score Summary (non-reference cells):\n")
  non_ref_idx <- which(!object$metadata$is_reference)

  probe_summary <- data.frame(
    probe_id = colnames(object$scores),
    mean = colMeans(object$scores[non_ref_idx, , drop = FALSE], na.rm = TRUE),
    sd = apply(object$scores[non_ref_idx, , drop = FALSE], 2, sd, na.rm = TRUE)
  )
  probe_summary <- probe_summary[order(-probe_summary$mean), ]
  print(head(probe_summary, 10), row.names = FALSE)

  invisible(object)
}
