#' Visualization Module for spatialCNV
#'
#' Functions for visualizing CNV probe scores, classifications, and genome-wide patterns.
#'
#' @name visualization
#' @importFrom ggplot2 ggplot aes geom_point geom_rect geom_line geom_violin
#' @importFrom ggplot2 geom_boxplot geom_histogram geom_bar geom_segment
#' @importFrom ggplot2 scale_fill_gradient2 scale_color_gradient2 scale_fill_manual scale_color_manual
#' @importFrom ggplot2 theme_minimal theme_classic theme element_blank element_text element_rect
#' @importFrom ggplot2 labs facet_wrap facet_grid coord_cartesian guides guide_colorbar
#' @importFrom ggplot2 scale_x_continuous scale_y_continuous annotation_custom geom_smooth
#' @importFrom ggplot2 geom_hline geom_jitter geom_text coord_flip coord_fixed annotate
#' @importFrom grDevices colorRampPalette pdf dev.off
#' @importFrom stats loess predict density
NULL

#' Plot CNV Heatmap
#'
#' Creates a heatmap of CNV probe z-scores across cells, with optional
#' classification annotations.
#'
#' @param scores A spatialCNV_scores object.
#' @param classification Optional spatialCNV_classification object for cell annotations.
#' @param max_cells Maximum number of cells to plot. Default 4000.
#' @param cluster_rows Logical. Cluster rows (cells)? Default TRUE.
#' @param cluster_cols Logical. Cluster columns (probes)? Default FALSE (uses chromosome order).
#' @param show_rownames Logical. Show cell IDs? Default FALSE.
#' @param annotation_cols Character vector of metadata columns to show as annotations.
#' @param filename Optional path to save PDF.
#' @param width PDF width in inches. Default 10.
#' @param height PDF height in inches. Default 8.
#'
#' @return A pheatmap object (invisibly if filename provided).
#'
#' @export
#' @examples
#' \dontrun{
#' plot_cnv_heatmap(scores, classification)
#' plot_cnv_heatmap(scores, classification, filename = "cnv_heatmap.pdf")
#' }
plot_cnv_heatmap <- function(scores,
                              classification = NULL,
                              max_cells = 4000,
                              cluster_rows = FALSE,
                              cluster_cols = FALSE,
                              show_rownames = FALSE,
                              annotation_cols = NULL,
                              filename = NULL,
                              width = 10,
                              height = 8) {

  if (!requireNamespace("pheatmap", quietly = TRUE)) {
    stop("Package 'pheatmap' required. Install with: install.packages('pheatmap')")
  }

  if (!inherits(scores, "spatialCNV_scores")) {
    stop("scores must be a spatialCNV_scores object")
  }

  # Get score matrix
  score_mat <- scores$scores
  n_cells <- nrow(score_mat)

  # Subsample cells if needed
  if (n_cells > max_cells) {
    if (!is.null(classification)) {
      # Stratified sampling by classification
      labels <- classification$labels
      n_per_class <- max_cells / 2

      cnv_idx <- which(labels == "CNV_altered")
      diploid_idx <- which(labels == "diploid")

      if (length(cnv_idx) > n_per_class) {
        cnv_idx <- sample(cnv_idx, n_per_class)
      }
      if (length(diploid_idx) > n_per_class) {
        diploid_idx <- sample(diploid_idx, n_per_class)
      }

      keep_idx <- c(cnv_idx, diploid_idx)
    } else {
      keep_idx <- sample(n_cells, max_cells)
    }

    score_mat <- score_mat[keep_idx, , drop = FALSE]
    message(sprintf("Subsampled to %d cells for visualization", nrow(score_mat)))
  }

  # Order probes by event type (GAIN first, then LOSS), then by chromosome position
  probes <- scores$probes
  chr_order <- c(paste0("chr", 1:22), "chrX", "chrY")
  probes$chr_num <- match(probes$chr, chr_order)
  probes$event_order <- ifelse(probes$event_type == "GAIN", 1,
                                ifelse(probes$event_type == "LOSS", 2, 3))
  probe_order <- order(probes$event_order, probes$chr_num, probes$start)
  score_mat <- score_mat[, probe_order, drop = FALSE]

  # Order cells by classification (CNV_altered first, then diploid) - random within groups
  if (!is.null(classification)) {
    cell_ids <- rownames(score_mat)
    cell_labels <- as.character(classification$labels[cell_ids])

    # Get indices for each group and shuffle within
    cnv_idx <- which(cell_labels == "CNV_altered")
    diploid_idx <- which(cell_labels == "diploid")
    cnv_idx <- sample(cnv_idx)  # randomize within group
    diploid_idx <- sample(diploid_idx)  # randomize within group

    # CNV_altered first, then diploid
    cnv_order <- c(cnv_idx, diploid_idx)
    score_mat <- score_mat[cnv_order, , drop = FALSE]
  }

  # Cap values for visualization
  score_mat[score_mat > 3] <- 3
  score_mat[score_mat < -3] <- -3

  # Create annotation data frame
  annotation_row <- NULL
  if (!is.null(classification) || !is.null(annotation_cols)) {
    annotation_row <- data.frame(row.names = rownames(score_mat))

    if (!is.null(classification)) {
      cell_ids <- rownames(score_mat)
      annotation_row$Classification <- as.character(classification$labels[cell_ids])
    }

    if (!is.null(annotation_cols)) {
      for (col in annotation_cols) {
        if (col %in% names(scores$metadata)) {
          cell_ids <- rownames(score_mat)
          idx <- match(cell_ids, scores$metadata$cell_id)
          annotation_row[[col]] <- scores$metadata[[col]][idx]
        }
      }
    }
  }

  # Create probe annotation (CNV type only, no chromosome)
  annotation_col <- data.frame(
    `CNV Type` = probes$event_type[probe_order],
    row.names = colnames(score_mat),
    check.names = FALSE
  )

  # Define colors
  colors <- colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(100)

  # Annotation colors
  ann_colors <- list(
    Classification = c("CNV_altered" = "#E41A1C", "diploid" = "#377EB8"),
    `CNV Type` = c("GAIN" = "#E41A1C", "LOSS" = "#377EB8", "UNKNOWN" = "#999999")
  )

  # Calculate gap position to separate CNV_altered from diploid
  gaps_row <- NULL
  if (!is.null(classification) && !cluster_rows) {
    cell_ids <- rownames(score_mat)
    cell_labels <- as.character(classification$labels[cell_ids])
    n_cnv <- sum(cell_labels == "CNV_altered")
    if (n_cnv > 0 && n_cnv < length(cell_labels)) {
      gaps_row <- n_cnv
    }
  }

  # Calculate gap position to separate GAIN from LOSS probes
  gaps_col <- NULL
  probe_events <- probes$event_type[probe_order]
  n_gain <- sum(probe_events == "GAIN")
  if (n_gain > 0 && n_gain < length(probe_events)) {
    gaps_col <- n_gain
  }

  # Create heatmap
  if (!is.null(filename)) {
    pdf(filename, width = width, height = height)
  }

  p <- pheatmap::pheatmap(
    score_mat,
    color = colors,
    breaks = seq(-3, 3, length.out = 101),
    cluster_rows = cluster_rows,
    cluster_cols = cluster_cols,
    show_rownames = show_rownames,
    show_colnames = TRUE,
    annotation_row = annotation_row,
    annotation_col = annotation_col,
    annotation_colors = ann_colors,
    gaps_row = gaps_row,
    gaps_col = gaps_col,
    fontsize_col = 8,
    main = "CNV Probe Z-Scores"
  )

  if (!is.null(filename)) {
    dev.off()
    message(sprintf("Heatmap saved to: %s", filename))
    invisible(p)
  } else {
    p
  }
}

#' Plot Genome-Wide CNV Profile (Two-Track)
#'
#' Creates a two-panel genome-wide figure. The top track shows per-gene
#' log2 fold-change as transparent dots with colored probe-region ribbons
#' overlaid, conveying that the genome is noisy but probes capture signal.
#' The bottom track shows probe-level effect sizes (Cohen's d) as bars at
#' their genomic positions, connecting the genome view to probe results.
#'
#' @param log2fc_data Data.frame from compute_log2fc() with columns:
#'   gene, chr, start, log2fc.
#' @param probes A spatialCNV_probes object with columns: probe_id, chr,
#'   start, end, event_type.
#' @param stats Probe stats from compute_probe_stats(). Must contain
#'   probe_id, event_type, effect_size, validated.
#' @param ylim_top Y-axis limits for top panel. Default c(-1.5, 1.5).
#' @param point_size Size of per-gene dots. Default 0.3.
#' @param point_alpha Alpha of per-gene dots. Default 0.25.
#' @param title Plot title. Default "Genome-Wide CNV Profile".
#'
#' @return A patchwork object (two ggplots stacked vertically).
#'
#' @export
#' @importFrom patchwork plot_layout
plot_genome_wide <- function(log2fc_data,
                              probes = NULL,
                              stats = NULL,
                              ylim_top = c(-1.5, 1.5),
                              point_size = 0.3,
                              point_alpha = 0.25,
                              title = "Genome-Wide CNV Profile") {

  required_cols <- c("gene", "chr", "start", "log2fc")
  if (!all(required_cols %in% names(log2fc_data))) {
    stop("log2fc_data must have columns: ", paste(required_cols, collapse = ", "))
  }
  if (is.null(probes) || is.null(stats)) {
    stop("Both probes and stats are required for the two-track plot")
  }

  # --- Shared coordinate system ---
  log2fc_data$chr <- standardize_chr(log2fc_data$chr)
  chr_order <- c(paste0("chr", 1:22), "chrX", "chrY")
  log2fc_data <- log2fc_data[log2fc_data$chr %in% chr_order, ]
  log2fc_data$chr <- factor(log2fc_data$chr, levels = chr_order)

  chr_sizes <- tapply(log2fc_data$start, log2fc_data$chr, max)
  chr_sizes[is.na(chr_sizes)] <- 0
  chr_offsets <- c(0, cumsum(as.numeric(chr_sizes[-length(chr_sizes)])))
  names(chr_offsets) <- chr_order

  log2fc_data$cum_pos <- log2fc_data$start + chr_offsets[as.character(log2fc_data$chr)]
  log2fc_data <- log2fc_data[order(log2fc_data$cum_pos), ]

  chr_mids <- tapply(log2fc_data$cum_pos, log2fc_data$chr, function(x) mean(range(x)))
  chr_mids <- chr_mids[!is.na(chr_mids)]

  # Chromosome background bands
  chr_bounds <- data.frame(
    chr = chr_order,
    xmin = chr_offsets,
    xmax = chr_offsets + chr_sizes,
    stringsAsFactors = FALSE
  )
  chr_bounds <- chr_bounds[chr_bounds$xmax > chr_bounds$xmin, ]
  chr_bounds$shade <- rep(c("a", "b"), length.out = nrow(chr_bounds))

  x_range <- c(min(chr_bounds$xmin), max(chr_bounds$xmax))

  # Probe positions (merge stats with probe coordinates)
  probe_df <- merge(
    stats[, c("probe_id", "event_type", "effect_size", "validated")],
    probes[, c("probe_id", "chr", "start", "end")],
    by = "probe_id"
  )
  probe_df$chr <- standardize_chr(probe_df$chr)
  probe_df <- probe_df[probe_df$chr %in% names(chr_offsets), ]
  probe_df$xmin <- probe_df$start + chr_offsets[probe_df$chr]
  probe_df$xmax <- probe_df$end + chr_offsets[probe_df$chr]
  probe_df$xmid <- (probe_df$xmin + probe_df$xmax) / 2

  # --- TOP PANEL: per-gene noise + probe ribbons ---
  p_top <- ggplot2::ggplot(log2fc_data, ggplot2::aes(x = .data$cum_pos, y = .data$log2fc)) +
    # Chromosome bands
    ggplot2::geom_rect(
      data = chr_bounds,
      ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax,
                   ymin = ylim_top[1], ymax = ylim_top[2], fill = .data$shade),
      inherit.aes = FALSE, alpha = 0.3
    ) +
    ggplot2::scale_fill_manual(values = c("a" = "white", "b" = "#F0F0F0"), guide = "none") +
    # Probe ribbons
    ggplot2::geom_rect(
      data = probe_df,
      ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax,
                   ymin = ifelse(.data$event_type == "GAIN", 0, ylim_top[1]),
                   ymax = ifelse(.data$event_type == "GAIN", ylim_top[2], 0)),
      fill = ifelse(probe_df$event_type == "GAIN", "#D62728", "#1F77B4"),
      alpha = ifelse(probe_df$validated, 0.35, 0.15),
      inherit.aes = FALSE
    ) +
    # Borders on validated probe ribbons
    ggplot2::geom_rect(
      data = probe_df[probe_df$validated, ],
      ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax,
                   ymin = ifelse(.data$event_type == "GAIN", 0, ylim_top[1]),
                   ymax = ifelse(.data$event_type == "GAIN", ylim_top[2], 0)),
      fill = NA,
      color = ifelse(probe_df$event_type[probe_df$validated] == "GAIN", "#D62728", "#1F77B4"),
      linewidth = 0.5,
      inherit.aes = FALSE
    ) +
    # Per-gene dots (small, transparent = noise)
    ggplot2::geom_point(size = point_size, alpha = point_alpha,
                        color = "grey30", shape = 16) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed",
                        color = "gray50", linewidth = 0.4) +
    ggplot2::scale_x_continuous(
      breaks = as.numeric(chr_mids),
      labels = gsub("chr", "", names(chr_mids)),
      expand = c(0.005, 0)
    ) +
    ggplot2::coord_cartesian(ylim = ylim_top, xlim = x_range) +
    ggplot2::labs(y = "Log2 FC\n(Cancer vs Ref)", title = title) +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(
      axis.title.x = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      axis.line.x = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold", size = 13),
      plot.margin = ggplot2::margin(t = 5, r = 10, b = 0, l = 10)
    )

  # --- BOTTOM PANEL: probe effect-size bars ---
  bar_df <- probe_df
  bar_df$bar_color <- ifelse(
    bar_df$validated & bar_df$event_type == "GAIN", "#D62728",
    ifelse(bar_df$validated & bar_df$event_type == "LOSS", "#1F77B4",
    ifelse(!bar_df$validated & bar_df$event_type == "GAIN", "#FAAFAF", "#A6C8E0"))
  )
  bar_df$bar_alpha <- ifelse(bar_df$validated, 1.0, 0.5)
  bar_df$label <- sub("_(gain|loss)$", "", bar_df$probe_id)

  ylim_bot <- c(
    min(bar_df$effect_size, -0.1) - 0.15,
    max(bar_df$effect_size, 0.1) + 0.15
  )

  validated_bars <- bar_df[bar_df$validated, ]

  p_bot <- ggplot2::ggplot(bar_df) +
    # Chromosome bands
    ggplot2::geom_rect(
      data = chr_bounds,
      ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax,
                   ymin = ylim_bot[1], ymax = ylim_bot[2], fill = .data$shade),
      alpha = 0.3
    ) +
    ggplot2::scale_fill_manual(values = c("a" = "white", "b" = "#F0F0F0"), guide = "none") +
    # Bars
    ggplot2::geom_rect(
      ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax,
                   ymin = 0, ymax = .data$effect_size),
      fill = bar_df$bar_color, alpha = bar_df$bar_alpha,
      color = "grey30", linewidth = 0.3
    ) +
    # Labels only for validated probes
    ggplot2::geom_text(
      data = validated_bars,
      ggplot2::aes(x = .data$xmid,
                   y = .data$effect_size + sign(.data$effect_size) * 0.06,
                   label = .data$label),
      size = 2.8, fontface = "bold", color = "black"
    ) +
    ggplot2::geom_hline(yintercept = 0, linetype = "solid",
                        color = "gray40", linewidth = 0.4) +
    ggplot2::scale_x_continuous(
      breaks = as.numeric(chr_mids),
      labels = gsub("chr", "", names(chr_mids)),
      expand = c(0.005, 0)
    ) +
    ggplot2::coord_cartesian(ylim = ylim_bot, xlim = x_range) +
    ggplot2::labs(x = "Chromosome", y = "Probe Effect Size\n(Cohen's d)") +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(size = 8),
      panel.grid = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(t = 0, r = 10, b = 5, l = 10)
    )

  # Combine with patchwork
  p_top / p_bot + patchwork::plot_layout(heights = c(3, 2))
}

#' Plot Spatial CNV Projection
#'
#' Creates a spatial plot showing CNV scores or classification overlaid on
#' tissue coordinates. When multiple biopsies or timepoints are present,
#' use \code{facet_col} to split into separate panels with free scales.
#'
#' @param seurat_obj A Seurat object with spatial coordinates.
#' @param scores Optional spatialCNV_scores object.
#' @param classification Optional spatialCNV_classification object.
#' @param feature What to plot: "classification", "cnv_burden", or a probe_id.
#' @param coord_cols Column names for x,y coordinates. Default c("x_global_px", "y_global_px").
#' @param facet_col Optional metadata column to facet by (e.g. "Timepoint").
#' @param point_size Point size. Default 0.3.
#' @param point_shape Point shape. Default 20 (filled circle).
#' @param stroke Point border stroke width. Default 0 (no border).
#' @param alpha Point alpha. Default 0.8.
#' @param limits Limits for color scale. Default c(-3, 3) for continuous.
#'
#' @return A ggplot object.
#'
#' @export
plot_spatial_cnv <- function(seurat_obj,
                              scores = NULL,
                              classification = NULL,
                              feature = "classification",
                              coord_cols = c("x_global_px", "y_global_px"),
                              facet_col = NULL,
                              point_size = 0.3,
                              point_shape = 20,
                              stroke = 0,
                              alpha = 0.8,
                              limits = c(-3, 3)) {

  missing_cols <- setdiff(coord_cols, names(seurat_obj@meta.data))
  if (length(missing_cols) > 0) {
    stop("Coordinate columns not found: ", paste(missing_cols, collapse = ", "))
  }

  plot_data <- data.frame(
    x = seurat_obj@meta.data[[coord_cols[1]]],
    y = seurat_obj@meta.data[[coord_cols[2]]],
    cell_id = colnames(seurat_obj),
    stringsAsFactors = FALSE
  )

  # Add facet column if requested
  if (!is.null(facet_col)) {
    if (!facet_col %in% names(seurat_obj@meta.data)) {
      stop("Facet column not found: ", facet_col)
    }
    plot_data$facet_var <- seurat_obj@meta.data[[facet_col]]
  }

  if (feature == "classification") {
    if (is.null(classification)) {
      stop("classification object required when feature = 'classification'")
    }
    plot_data$value <- as.character(classification$labels[plot_data$cell_id])
    is_categorical <- TRUE
  } else if (feature == "cnv_burden") {
    if (!is.null(classification)) {
      plot_data$value <- classification$cnv_burden[plot_data$cell_id]
    } else if (!is.null(scores)) {
      burden <- compute_cnv_burden(scores)
      plot_data$value <- burden[plot_data$cell_id]
    } else {
      stop("scores or classification object required for cnv_burden")
    }
    is_categorical <- FALSE
  } else if (feature == "confidence") {
    if (is.null(classification)) {
      stop("classification object required for confidence")
    }
    plot_data$value <- classification$confidence[plot_data$cell_id]
    is_categorical <- FALSE
    limits <- c(0.5, 1)
  } else {
    if (is.null(scores)) {
      stop("scores object required when plotting a probe")
    }
    if (!feature %in% colnames(scores$scores)) {
      stop("Probe not found: ", feature, ". Available: ",
           paste(colnames(scores$scores), collapse = ", "))
    }
    probe_scores <- scores$scores[, feature]
    plot_data$value <- probe_scores[plot_data$cell_id]
    is_categorical <- FALSE
  }

  plot_data <- plot_data[!is.na(plot_data$value), ]

  if (is_categorical) {
    p <- ggplot(plot_data, aes(x = x, y = y, color = value)) +
      geom_point(size = point_size, shape = point_shape, stroke = stroke, alpha = alpha) +
      scale_color_manual(
        values = c("CNV_altered" = "#E41A1C", "diploid" = "#377EB8"),
        name = "Classification"
      )
  } else {
    plot_data$value <- pmax(pmin(plot_data$value, limits[2]), limits[1])

    p <- ggplot(plot_data, aes(x = x, y = y, color = value)) +
      geom_point(size = point_size, shape = point_shape, stroke = stroke, alpha = alpha) +
      scale_color_gradient2(
        low = "#2166AC", mid = "white", high = "#B2182B",
        midpoint = 0, limits = limits,
        name = feature
      )
  }

  p <- p +
    labs(
      x = "X Position",
      y = "Y Position",
      title = paste("Spatial CNV:", feature)
    ) +
    theme_minimal() +
    theme(
      panel.grid = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank()
    )

  # Add faceting or coord_fixed
  if (!is.null(facet_col)) {
    # facet_wrap with free scales cannot use coord_fixed
    p <- p + facet_wrap(~ facet_var, scales = "free")
  } else {
    p <- p + coord_fixed()
  }

  p
}

#' Plot Probe Comparison
#'
#' Creates violin/box plots comparing probe scores between cancer and reference cells.
#'
#' @param scores A spatialCNV_scores object.
#' @param max_cells Maximum cells per group for plotting. Default 2000.
#' @param show_points Logical. Overlay individual points? Default FALSE.
#' @param point_alpha Alpha for points if shown. Default 0.1.
#'
#' @return A ggplot object.
#'
#' @export
plot_probe_comparison <- function(scores,
                                   max_cells = 2000,
                                   show_points = FALSE,
                                   point_alpha = 0.1) {

  if (!inherits(scores, "spatialCNV_scores")) {
    stop("scores must be a spatialCNV_scores object")
  }

  score_mat <- scores$scores
  is_reference <- scores$metadata$is_reference

  cancer_idx <- which(!is_reference)
  ref_idx <- which(is_reference)

  if (length(cancer_idx) > max_cells) {
    cancer_idx <- sample(cancer_idx, max_cells)
  }
  if (length(ref_idx) > max_cells) {
    ref_idx <- sample(ref_idx, max_cells)
  }

  keep_idx <- c(cancer_idx, ref_idx)

  plot_data <- data.frame(
    cell_id = rep(rownames(score_mat)[keep_idx], ncol(score_mat)),
    probe_id = rep(colnames(score_mat), each = length(keep_idx)),
    z_score = as.vector(score_mat[keep_idx, ]),
    group = rep(ifelse(is_reference[keep_idx], "Reference", "Cancer"), ncol(score_mat)),
    stringsAsFactors = FALSE
  )

  probes <- scores$probes
  chr_order <- c(paste0("chr", 1:22), "chrX", "chrY")
  probes$chr_num <- match(probes$chr, chr_order)
  probe_order <- probes$probe_id[order(probes$chr_num, probes$start)]
  plot_data$probe_id <- factor(plot_data$probe_id, levels = probe_order)

  p <- ggplot(plot_data, aes(x = group, y = z_score, fill = group)) +
    geom_violin(alpha = 0.7, draw_quantiles = 0.5) +
    geom_boxplot(width = 0.2, outlier.shape = NA, alpha = 0.9)

  if (show_points) {
    p <- p + geom_jitter(width = 0.1, alpha = point_alpha, size = 0.3)
  }

  p <- p +
    facet_wrap(~ probe_id, scales = "free_y", ncol = 4) +
    scale_fill_manual(values = c("Cancer" = "#E41A1C", "Reference" = "#377EB8")) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
    labs(
      x = "",
      y = "Z-Score",
      title = "CNV Probe Scores: Cancer vs Reference",
      fill = "Group"
    ) +
    theme_minimal() +
    theme(
      panel.grid = element_blank(),
      strip.text = element_text(size = 8, face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.position = "bottom"
    )

  p
}

#' Plot Classification Summary
#'
#' Creates a multi-panel summary figure showing classification results.
#'
#' @param classification A spatialCNV_classification object.
#' @param stats Optional probe stats from compute_probe_stats().
#'
#' @return A patchwork composite ggplot.
#'
#' @export
plot_classification_summary <- function(classification, stats = NULL) {

  if (!requireNamespace("patchwork", quietly = TRUE)) {
    stop("Package 'patchwork' required. Install with: install.packages('patchwork')")
  }

  if (!inherits(classification, "spatialCNV_classification")) {
    stop("classification must be a spatialCNV_classification object")
  }

  burden_data <- data.frame(
    cnv_burden = classification$cnv_burden,
    class = as.character(classification$labels),
    stringsAsFactors = FALSE
  )

  p1 <- ggplot(burden_data, aes(x = cnv_burden, fill = class)) +
    geom_histogram(bins = 50, alpha = 0.7, position = "identity") +
    scale_fill_manual(values = c("CNV_altered" = "#E41A1C", "diploid" = "#377EB8")) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray40") +
    labs(x = "CNV Burden Score", y = "Count", title = "CNV Burden Distribution", fill = "Class") +
    theme_minimal() +
    theme(legend.position = "bottom", panel.grid = element_blank())

  conf_data <- data.frame(
    confidence = classification$confidence,
    class = as.character(classification$labels)
  )

  p2 <- ggplot(conf_data, aes(x = confidence, fill = class)) +
    geom_histogram(bins = 30, alpha = 0.7, position = "identity") +
    scale_fill_manual(values = c("CNV_altered" = "#E41A1C", "diploid" = "#377EB8")) +
    labs(x = "Classification Confidence", y = "Count", title = "Confidence Distribution", fill = "Class") +
    theme_minimal() +
    theme(legend.position = "none", panel.grid = element_blank())

  class_counts <- table(classification$labels)
  class_df <- data.frame(
    class = names(class_counts),
    count = as.numeric(class_counts),
    stringsAsFactors = FALSE
  )
  class_df$pct <- round(100 * class_df$count / sum(class_df$count), 1)

  p3 <- ggplot(class_df, aes(x = class, y = count, fill = class)) +
    geom_bar(stat = "identity", width = 0.7) +
    geom_text(aes(label = paste0(count, "\n(", pct, "%)")), vjust = -0.5, size = 3) +
    scale_fill_manual(values = c("CNV_altered" = "#E41A1C", "diploid" = "#377EB8")) +
    labs(x = "", y = "Number of Cells", title = "Classification Summary") +
    theme_minimal() +
    theme(legend.position = "none", panel.grid = element_blank()) +
    coord_cartesian(ylim = c(0, max(class_df$count) * 1.15))

  if (!is.null(stats)) {
    stats_df <- stats[order(-stats$effect_size), ]
    stats_df$probe_id <- factor(stats_df$probe_id, levels = rev(stats_df$probe_id))
    stats_df$validated_label <- ifelse(stats_df$validated, "Validated", "Not Validated")

    p4 <- ggplot(stats_df, aes(x = probe_id, y = effect_size, fill = validated_label)) +
      geom_bar(stat = "identity") +
      geom_hline(yintercept = 0, color = "black") +
      geom_hline(yintercept = 0.3, linetype = "dashed", color = "gray40") +
      scale_fill_manual(values = c("Validated" = "#4DAF4A", "Not Validated" = "#999999")) +
      coord_flip() +
      labs(x = "", y = "Effect Size", title = "Probe Validation", fill = "") +
      theme_minimal() +
      theme(legend.position = "bottom", panel.grid = element_blank())

    combined <- (p1 | p2) / (p3 | p4)
  } else {
    combined <- (p1 | p2) / p3
  }

  combined <- combined + patchwork::plot_annotation(
    title = "spatialCNV Classification Summary",
    theme = theme(plot.title = element_text(size = 14, face = "bold", hjust = 0.5))
  )

  combined
}

#' Plot Probe Browser View
#'
#' Creates a detailed view of a single probe region showing gene positions,
#' expression fold-changes, and a mini spatial map.
#'
#' @param probe_id The probe ID to visualize.
#' @param probes A spatialCNV_probes object with gene mappings.
#' @param log2fc_data Data.frame from compute_log2fc().
#' @param seurat_obj Optional Seurat object for spatial mini-map.
#' @param scores Optional spatialCNV_scores for spatial coloring.
#' @param coord_cols Column names for spatial coordinates.
#'
#' @return A patchwork composite ggplot.
#'
#' @export
plot_probe_browser <- function(probe_id,
                                probes,
                                log2fc_data,
                                seurat_obj = NULL,
                                scores = NULL,
                                coord_cols = c("x_global_px", "y_global_px")) {

  if (!requireNamespace("patchwork", quietly = TRUE)) {
    stop("Package 'patchwork' required. Install with: install.packages('patchwork')")
  }

  probe_idx <- which(probes$probe_id == probe_id)
  if (length(probe_idx) == 0) {
    stop("Probe not found: ", probe_id)
  }

  probe <- probes[probe_idx, ]
  probe_genes <- probes$genes[[probe_idx]]

  log2fc_data$chr <- standardize_chr(log2fc_data$chr)
  probe_log2fc <- log2fc_data[
    log2fc_data$chr == probe$chr &
      log2fc_data$start >= probe$start &
      log2fc_data$start <= probe$end,
  ]

  p1 <- ggplot() +
    geom_rect(
      aes(xmin = probe$start / 1e6, xmax = probe$end / 1e6, ymin = 0, ymax = 1),
      fill = ifelse(probe$event_type == "GAIN", "#FFCCCC", "#CCCCFF"),
      color = ifelse(probe$event_type == "GAIN", "#E41A1C", "#377EB8"),
      linewidth = 1
    ) +
    geom_segment(
      data = probe_log2fc,
      aes(x = start / 1e6, xend = start / 1e6, y = 0.2, yend = 0.8),
      color = "black", linewidth = 0.5
    ) +
    labs(x = paste0(probe$chr, " (Mb)"), y = "", title = paste0(probe_id, " - ", probe$event_type)) +
    theme_minimal() +
    theme(
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      panel.grid = element_blank()
    )

  if (nrow(probe_log2fc) > 0) {
    probe_log2fc <- probe_log2fc[order(probe_log2fc$start), ]
    probe_log2fc$gene <- factor(probe_log2fc$gene, levels = probe_log2fc$gene)

    p2 <- ggplot(probe_log2fc, aes(x = gene, y = log2fc, fill = log2fc > 0)) +
      geom_bar(stat = "identity") +
      geom_hline(yintercept = 0, color = "black") +
      scale_fill_manual(values = c("TRUE" = "#E41A1C", "FALSE" = "#377EB8"), guide = "none") +
      coord_flip() +
      labs(x = "", y = "Log2 Fold-Change", title = paste0("Genes in ", probe_id, " (n=", nrow(probe_log2fc), ")")) +
      theme_minimal() +
      theme(panel.grid = element_blank())
  } else {
    p2 <- ggplot() +
      annotate("text", x = 0.5, y = 0.5, label = "No genes found in region") +
      theme_void()
  }

  if (!is.null(seurat_obj) && !is.null(scores) && probe_id %in% colnames(scores$scores)) {
    p3 <- plot_spatial_cnv(
      seurat_obj,
      scores = scores,
      feature = probe_id,
      coord_cols = coord_cols,
      point_size = 0.1,
      alpha = 0.5
    ) +
      labs(title = paste0("Spatial: ", probe_id)) +
      theme(legend.position = "right")
  } else {
    p3 <- ggplot() +
      annotate("text", x = 0.5, y = 0.5, label = "No spatial data") +
      theme_void()
  }

  combined <- (p1 / p2) | p3
  combined <- combined + patchwork::plot_annotation(
    title = paste0("Probe Browser: ", probe_id),
    theme = theme(plot.title = element_text(size = 14, face = "bold"))
  )

  combined
}
