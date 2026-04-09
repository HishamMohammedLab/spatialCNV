#' Classification Module for spatialCNV
#'
#' Functions to classify cells as CNV-altered vs diploid based on probe scores.
#'
#' @name classification
#' @importFrom stats glm predict kmeans dist
#' @importFrom mclust Mclust mclustBIC
NULL

#' Classify Cells as CNV-Altered or Diploid
#'
#' Uses CNV probe scores to classify cells into CNV-altered vs diploid categories
#' using GMM, threshold, or supervised methods.
#'
#' @param scores A spatialCNV_scores object.
#' @param method Classification method: "gmm" (default), "threshold", "kmeans", or "supervised".
#' @param features Which probes to use: "validated", "all", or character vector of probe_ids.
#'   Default "all".
#' @param n_components For GMM/kmeans, number of clusters. Default 2.
#' @param threshold For threshold method, manual cutoff on CNV burden. If NULL, uses median.
#' @param labels For supervised method, named vector of known labels for training.
#' @param stats Optional probe stats from compute_probe_stats() for "validated" selection.
#' @param burden_method How to aggregate probes: "sum", "mean", or "max". Default "sum".
#'
#' @return A spatialCNV_classification S3 object containing:
#'   - labels: Factor of cell classifications ("CNV_altered", "diploid")
#'   - confidence: Numeric vector (0 to 1) of classification confidence
#'   - cnv_burden: Per-cell CNV burden scores used for classification
#'   - model: The fitted model object
#'   - summary: Table with n_cells, mean_burden per class
#'   - method: Which method was used
#'   - params: Parameters used
#'
#' @export
#' @examples
#' \dontrun{
#' # GMM classification (default)
#' classification <- classify_cells(scores)
#'
#' # Threshold-based
#' classification <- classify_cells(scores, method = "threshold", threshold = 2.0)
#'
#' # Using only validated probes
#' stats <- compute_probe_stats(scores, cancer_group = "Cancer")
#' classification <- classify_cells(scores, features = "validated", stats = stats)
#' }
classify_cells <- function(scores,
                            method = "gmm",
                            features = "all",
                            n_components = 2,
                            threshold = NULL,
                            labels = NULL,
                            stats = NULL,
                            burden_method = "sum") {

  if (!inherits(scores, "spatialCNV_scores")) {
    stop("scores must be a spatialCNV_scores object")
  }

  # Compute CNV burden
  cnv_burden <- compute_cnv_burden(
    scores,
    which_probes = features,
    method = burden_method,
    stats = stats
  )

  n_cells <- length(cnv_burden)
  cell_ids <- names(cnv_burden)

  # Initialize outputs
  cell_labels <- character(n_cells)
  confidence <- numeric(n_cells)
  model <- NULL

  # Classify based on method
  if (method == "gmm") {
    # Gaussian Mixture Model using mclust
    if (!requireNamespace("mclust", quietly = TRUE)) {
      stop("Package 'mclust' required for GMM classification. Install with: install.packages('mclust')")
    }

    message("Fitting GMM with ", n_components, " components...")

    # Fit GMM
    gmm_fit <- mclust::Mclust(cnv_burden, G = n_components, modelNames = "V", verbose = FALSE)

    if (is.null(gmm_fit)) {
      warning("GMM fitting failed. Falling back to kmeans.")
      method <- "kmeans"
    } else {
      # Get cluster assignments
      clusters <- gmm_fit$classification

      # Identify which cluster has higher mean (CNV-altered)
      cluster_means <- tapply(cnv_burden, clusters, mean)
      cnv_cluster <- which.max(cluster_means)
      diploid_cluster <- which.min(cluster_means)

      # Assign labels
      cell_labels <- ifelse(clusters == cnv_cluster, "CNV_altered", "diploid")

      # Confidence from posterior probabilities
      posteriors <- gmm_fit$z
      confidence <- apply(posteriors, 1, max)

      model <- gmm_fit

      message(sprintf("GMM: %d CNV-altered (mean=%.2f), %d diploid (mean=%.2f)",
                      sum(cell_labels == "CNV_altered"),
                      cluster_means[cnv_cluster],
                      sum(cell_labels == "diploid"),
                      cluster_means[diploid_cluster]))
    }
  }

  if (method == "kmeans") {
    message("Fitting k-means with ", n_components, " clusters...")

    # K-means clustering
    km_fit <- kmeans(cnv_burden, centers = n_components, nstart = 25)

    # Identify clusters
    cluster_means <- km_fit$centers[, 1]
    cnv_cluster <- which.max(cluster_means)
    diploid_cluster <- which.min(cluster_means)

    # Assign labels
    cell_labels <- ifelse(km_fit$cluster == cnv_cluster, "CNV_altered", "diploid")

    # Confidence based on distance to cluster centers
    # Normalize so cells at center have high confidence
    distances_to_own <- numeric(n_cells)
    for (i in seq_len(n_cells)) {
      own_center <- km_fit$centers[km_fit$cluster[i], 1]
      distances_to_own[i] <- abs(cnv_burden[i] - own_center)
    }
    max_dist <- max(distances_to_own)
    confidence <- 1 - (distances_to_own / (max_dist + 0.01))

    model <- km_fit

    message(sprintf("K-means: %d CNV-altered (mean=%.2f), %d diploid (mean=%.2f)",
                    sum(cell_labels == "CNV_altered"),
                    cluster_means[cnv_cluster],
                    sum(cell_labels == "diploid"),
                    cluster_means[diploid_cluster]))
  }

  if (method == "threshold") {
    # Threshold-based classification
    if (is.null(threshold)) {
      # Use median of non-reference cells as default threshold
      non_ref_idx <- which(!scores$metadata$is_reference)
      threshold <- median(cnv_burden[non_ref_idx])
      message(sprintf("Using median threshold: %.2f", threshold))
    }

    cell_labels <- ifelse(cnv_burden >= threshold, "CNV_altered", "diploid")

    # Confidence based on distance from threshold
    dist_from_threshold <- abs(cnv_burden - threshold)
    max_dist <- max(dist_from_threshold)
    confidence <- dist_from_threshold / (max_dist + 0.01)

    model <- list(threshold = threshold)

    message(sprintf("Threshold (%.2f): %d CNV-altered, %d diploid",
                    threshold,
                    sum(cell_labels == "CNV_altered"),
                    sum(cell_labels == "diploid")))
  }

  if (method == "supervised") {
    # Supervised classification using logistic regression
    if (is.null(labels)) {
      stop("labels required for supervised classification")
    }

    # Match labels to cells
    train_idx <- which(cell_ids %in% names(labels))
    if (length(train_idx) < 10) {
      stop("Need at least 10 labeled cells for supervised classification")
    }

    train_labels <- labels[cell_ids[train_idx]]
    train_burden <- cnv_burden[train_idx]

    # Fit logistic regression
    train_df <- data.frame(
      burden = train_burden,
      label = factor(train_labels, levels = c("diploid", "CNV_altered"))
    )

    lr_fit <- glm(label ~ burden, data = train_df, family = binomial())

    # Predict all cells
    pred_probs <- predict(lr_fit, newdata = data.frame(burden = cnv_burden), type = "response")
    cell_labels <- ifelse(pred_probs >= 0.5, "CNV_altered", "diploid")
    confidence <- ifelse(pred_probs >= 0.5, pred_probs, 1 - pred_probs)

    model <- lr_fit

    message(sprintf("Supervised: trained on %d cells, predicted %d CNV-altered, %d diploid",
                    length(train_idx),
                    sum(cell_labels == "CNV_altered"),
                    sum(cell_labels == "diploid")))
  }

  # Convert to factor
  cell_labels <- factor(cell_labels, levels = c("diploid", "CNV_altered"))
  names(cell_labels) <- cell_ids
  names(confidence) <- cell_ids

  # Create summary
  summary_df <- data.frame(
    class = levels(cell_labels),
    n_cells = as.vector(table(cell_labels)),
    mean_burden = tapply(cnv_burden, cell_labels, mean),
    sd_burden = tapply(cnv_burden, cell_labels, sd),
    stringsAsFactors = FALSE
  )

  # Create output object
  result <- list(
    labels = cell_labels,
    confidence = confidence,
    cnv_burden = cnv_burden,
    model = model,
    summary = summary_df,
    method = method,
    params = list(
      features = features,
      n_components = n_components,
      threshold = threshold,
      burden_method = burden_method
    )
  )

  class(result) <- c("spatialCNV_classification", "list")

  result
}

#' Refine Classification with Spatial Smoothing
#'
#' Applies spatial context to refine classifications. Cells surrounded by
#' cells of the opposite class have their confidence reduced.
#'
#' @param classification A spatialCNV_classification object.
#' @param seurat_obj A Seurat object with spatial coordinates in metadata.
#' @param k Number of nearest neighbors. Default 10.
#' @param disagreement_threshold Fraction of disagreeing neighbors to reduce confidence.
#'   Default 0.7.
#' @param coord_cols Column names for spatial coordinates.
#'   Default c("x_global_px", "y_global_px").
#' @param confidence_penalty How much to reduce confidence for disagreeing cells.
#'   Default 0.5 (halve the confidence).
#'
#' @return Updated spatialCNV_classification with refined confidence scores.
#'
#' @export
#' @examples
#' \dontrun{
#' classification <- classify_cells(scores)
#' classification <- refine_classification(classification, seurat_obj)
#' }
refine_classification <- function(classification,
                                   seurat_obj,
                                   k = 10,
                                   disagreement_threshold = 0.7,
                                   coord_cols = c("x_global_px", "y_global_px"),
                                   confidence_penalty = 0.5) {

  if (!inherits(classification, "spatialCNV_classification")) {
    stop("classification must be a spatialCNV_classification object")
  }

  # Check coordinate columns exist
  missing_cols <- setdiff(coord_cols, names(seurat_obj@meta.data))
  if (length(missing_cols) > 0) {
    warning("Coordinate columns not found: ", paste(missing_cols, collapse = ", "),
            ". Skipping spatial refinement.")
    return(classification)
  }

  # Get coordinates
  coords <- seurat_obj@meta.data[, coord_cols]
  coords <- as.matrix(coords)

  # Match cells
  cell_ids <- names(classification$labels)
  cell_idx <- match(cell_ids, rownames(coords))

  if (any(is.na(cell_idx))) {
    warning(sprintf("%d cells not found in spatial coordinates", sum(is.na(cell_idx))))
    cell_idx <- cell_idx[!is.na(cell_idx)]
    cell_ids <- cell_ids[!is.na(cell_idx)]
  }

  coords <- coords[cell_idx, ]
  n_cells <- nrow(coords)

  message(sprintf("Spatial refinement: %d cells, k=%d neighbors", n_cells, k))

  # Compute distance matrix (can be memory-intensive for large datasets)
  if (n_cells > 50000) {
    message("Large dataset - using approximate neighbors...")
    # For large datasets, sample and extrapolate
    # TODO: Implement more efficient approximate NN
  }

  # Compute pairwise distances
  dist_mat <- as.matrix(dist(coords))

  # For each cell, find k nearest neighbors and check agreement
  refined_confidence <- classification$confidence
  cells_refined <- 0

  for (i in seq_len(n_cells)) {
    cell_id <- cell_ids[i]

    # Get k nearest neighbors (excluding self)
    distances <- dist_mat[i, ]
    distances[i] <- Inf  # Exclude self
    neighbor_idx <- order(distances)[1:min(k, n_cells - 1)]
    neighbor_ids <- cell_ids[neighbor_idx]

    # Check class agreement
    own_class <- classification$labels[cell_id]
    neighbor_classes <- classification$labels[neighbor_ids]
    disagreement_rate <- mean(neighbor_classes != own_class)

    # Reduce confidence if surrounded by different class
    if (disagreement_rate >= disagreement_threshold) {
      refined_confidence[cell_id] <- refined_confidence[cell_id] * confidence_penalty
      cells_refined <- cells_refined + 1
    }
  }

  message(sprintf("Refined %d cells (%.1f%%) with high neighbor disagreement",
                  cells_refined, 100 * cells_refined / n_cells))

  # Update classification object
  classification$confidence <- refined_confidence
  classification$spatial_refined <- TRUE

  classification
}

#' Evaluate Classification Performance
#'
#' Evaluates classification quality against ground truth or using
#' unsupervised metrics.
#'
#' @param classification A spatialCNV_classification object.
#' @param ground_truth Optional named vector of true labels for evaluation.
#'   Values should be "CNV_altered" or "diploid" (or convertible).
#' @param positive_class Which class is "positive" for metrics. Default "CNV_altered".
#'
#' @return List containing:
#'   - If ground_truth provided: confusion_matrix, accuracy, sensitivity, specificity,
#'     precision, f1_score, balanced_accuracy
#'   - Always: separation (difference in means / pooled SD), bimodality_coefficient,
#'     silhouette_score (if cluster package available)
#'
#' @export
#' @examples
#' \dontrun{
#' # Evaluate against known cell type annotations
#' ground_truth <- ifelse(seurat_obj$Lineage == "Cancer", "CNV_altered", "diploid")
#' names(ground_truth) <- colnames(seurat_obj)
#' eval_results <- evaluate_classification(classification, ground_truth)
#' }
evaluate_classification <- function(classification,
                                     ground_truth = NULL,
                                     positive_class = "CNV_altered") {

  if (!inherits(classification, "spatialCNV_classification")) {
    stop("classification must be a spatialCNV_classification object")
  }

  results <- list()

  # Unsupervised metrics (always computed)

  # 1. Separation: difference in means / pooled SD
  burden <- classification$cnv_burden
  labels <- classification$labels

  mean_cnv <- mean(burden[labels == "CNV_altered"])
  mean_diploid <- mean(burden[labels == "diploid"])
  sd_cnv <- sd(burden[labels == "CNV_altered"])
  sd_diploid <- sd(burden[labels == "diploid"])
  n_cnv <- sum(labels == "CNV_altered")
  n_diploid <- sum(labels == "diploid")

  pooled_sd <- sqrt(((n_cnv - 1) * sd_cnv^2 + (n_diploid - 1) * sd_diploid^2) /
                      (n_cnv + n_diploid - 2))

  results$separation <- (mean_cnv - mean_diploid) / pooled_sd
  results$effect_size_cohens_d <- results$separation  # Same as Cohen's d

  # 2. Bimodality coefficient
  # BC = (skewness^2 + 1) / (kurtosis + 3 * (n-1)^2 / ((n-2)(n-3)))
  n <- length(burden)
  m2 <- sum((burden - mean(burden))^2) / n
  m3 <- sum((burden - mean(burden))^3) / n
  m4 <- sum((burden - mean(burden))^4) / n
  skewness <- m3 / (m2^1.5)
  kurtosis <- m4 / (m2^2) - 3

  results$bimodality_coefficient <- (skewness^2 + 1) /
    (kurtosis + 3 * (n - 1)^2 / ((n - 2) * (n - 3)))

  # 3. Mean confidence
  results$mean_confidence <- mean(classification$confidence)

  # 4. Class distribution
  results$class_distribution <- table(labels)

  # Supervised metrics (if ground truth provided)
  if (!is.null(ground_truth)) {
    # Match cells
    common_cells <- intersect(names(classification$labels), names(ground_truth))
    if (length(common_cells) == 0) {
      warning("No matching cells between classification and ground_truth")
    } else {
      pred <- classification$labels[common_cells]
      true <- ground_truth[common_cells]

      # Standardize ground truth labels
      true <- ifelse(true %in% c("CNV_altered", "Cancer", "cancer", "1", "TRUE", TRUE),
                     "CNV_altered", "diploid")
      true <- factor(true, levels = c("diploid", "CNV_altered"))

      # Confusion matrix
      cm <- table(Predicted = pred, Actual = true)
      results$confusion_matrix <- cm

      # Extract values
      if (all(dim(cm) == 2)) {
        tp <- cm["CNV_altered", "CNV_altered"]
        tn <- cm["diploid", "diploid"]
        fp <- cm["CNV_altered", "diploid"]
        fn <- cm["diploid", "CNV_altered"]

        # Handle missing values
        tp <- ifelse(is.na(tp), 0, tp)
        tn <- ifelse(is.na(tn), 0, tn)
        fp <- ifelse(is.na(fp), 0, fp)
        fn <- ifelse(is.na(fn), 0, fn)

        total <- tp + tn + fp + fn

        results$accuracy <- (tp + tn) / total
        results$sensitivity <- tp / (tp + fn)  # True positive rate / Recall
        results$specificity <- tn / (tn + fp)  # True negative rate
        results$precision <- tp / (tp + fp)    # Positive predictive value
        results$f1_score <- 2 * results$precision * results$sensitivity /
          (results$precision + results$sensitivity)
        results$balanced_accuracy <- (results$sensitivity + results$specificity) / 2

        # Handle NaN
        results$sensitivity <- ifelse(is.nan(results$sensitivity), NA, results$sensitivity)
        results$specificity <- ifelse(is.nan(results$specificity), NA, results$specificity)
        results$precision <- ifelse(is.nan(results$precision), NA, results$precision)
        results$f1_score <- ifelse(is.nan(results$f1_score), NA, results$f1_score)
      }
    }
  }

  class(results) <- c("spatialCNV_evaluation", "list")
  results
}

#' Compare Classification to Cell Type Annotations
#'
#' Convenience function to compare classification results to existing
#' cell type annotations in Seurat metadata.
#'
#' @param classification A spatialCNV_classification object.
#' @param seurat_obj A Seurat object.
#' @param cell_type_col Column name containing cell type annotations.
#' @param cancer_types Character vector of cell type values considered "cancer".
#'
#' @return Evaluation results from evaluate_classification()
#'
#' @export
compare_to_celltype <- function(classification,
                                 seurat_obj,
                                 cell_type_col = "Lineage",
                                 cancer_types = "Cancer") {

  # Get cell types
  cell_types <- seurat_obj@meta.data[[cell_type_col]]
  names(cell_types) <- colnames(seurat_obj)

  # Create ground truth
  ground_truth <- ifelse(cell_types %in% cancer_types, "CNV_altered", "diploid")
  names(ground_truth) <- names(cell_types)

  # Evaluate
  evaluate_classification(classification, ground_truth)
}

#' Get Classification Metrics Summary
#'
#' Prints a formatted summary of classification evaluation results.
#'
#' @param evaluation A spatialCNV_evaluation object from evaluate_classification().
#'
#' @export
print_evaluation <- function(evaluation) {
  cat("\nspatialCNV Classification Evaluation\n")
  cat("=====================================\n\n")

  cat("Unsupervised Metrics:\n")
  cat(sprintf("  Separation (Cohen's d): %.3f\n", evaluation$separation))
  cat(sprintf("  Bimodality coefficient: %.3f\n", evaluation$bimodality_coefficient))
  cat(sprintf("  Mean confidence: %.3f\n", evaluation$mean_confidence))

  cat("\nClass Distribution:\n")
  print(evaluation$class_distribution)

  if (!is.null(evaluation$confusion_matrix)) {
    cat("\nSupervised Metrics (vs ground truth):\n")
    cat("\nConfusion Matrix:\n")
    print(evaluation$confusion_matrix)
    cat(sprintf("\n  Accuracy: %.3f\n", evaluation$accuracy))
    cat(sprintf("  Sensitivity (Recall): %.3f\n", evaluation$sensitivity))
    cat(sprintf("  Specificity: %.3f\n", evaluation$specificity))
    cat(sprintf("  Precision: %.3f\n", evaluation$precision))
    cat(sprintf("  F1 Score: %.3f\n", evaluation$f1_score))
    cat(sprintf("  Balanced Accuracy: %.3f\n", evaluation$balanced_accuracy))
  }

  invisible(evaluation)
}

#' Print method for spatialCNV_classification
#' @param x A spatialCNV_classification object
#' @param ... Additional arguments (ignored)
#' @export
print.spatialCNV_classification <- function(x, ...) {
  cat("spatialCNV Classification\n")
  cat("=========================\n")
  cat(sprintf("Method: %s\n", x$method))
  cat(sprintf("Total cells: %d\n", length(x$labels)))

  cat("\nClass distribution:\n")
  print(table(x$labels))

  cat(sprintf("\nMean confidence: %.3f\n", mean(x$confidence)))

  cat("\nClass summary:\n")
  print.data.frame(x$summary, row.names = FALSE)

  if (!is.null(x$spatial_refined) && x$spatial_refined) {
    cat("\n(Spatially refined)\n")
  }

  invisible(x)
}

#' Summary method for spatialCNV_classification
#' @param object A spatialCNV_classification object
#' @param ... Additional arguments (ignored)
#' @export
summary.spatialCNV_classification <- function(object, ...) {
  cat("\nspatialCNV Classification Summary\n")
  cat("==================================\n\n")

  cat(sprintf("Method: %s\n", object$method))

  cat("\nClass Summary:\n")
  print.data.frame(object$summary, row.names = FALSE)

  cat("\nConfidence Distribution:\n")
  print(summary(object$confidence))

  cat("\nCNV Burden by Class:\n")
  for (cls in levels(object$labels)) {
    burden <- object$cnv_burden[object$labels == cls]
    cat(sprintf("  %s: mean=%.2f, sd=%.2f, range=[%.2f, %.2f]\n",
                cls, mean(burden), sd(burden), min(burden), max(burden)))
  }

  invisible(object)
}
