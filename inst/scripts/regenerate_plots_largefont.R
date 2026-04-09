# Regenerate genome-wide plots, heatmaps, and classification summaries
# with doubled font sizes for all 4 patients.
#
# Does NOT alter the package code. Instead, modifies returned ggplot objects
# and calls pheatmap directly with larger fontsize.
#
# Author: Hisham Mohammed
# Date: 2026-02-07

library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)
devtools::load_all("~/Desktop/Spatial CosmX project/spatialCNV")

# ==============================================================================
# Config
# ==============================================================================

output_dir <- "~/Desktop/Spatial CosmX project/New Figures for paper/CNV_spatialCNV_Package/LargeFont/"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

seurat_path <- "~/Topic_UMAP_Publication/LR_Analysis/Epithelial_Analysis/SMMART_with_Lineage.rds"
gene_order_path <- "~/PatientD_Metacell_inferCNV/gene_order.txt"

# Theme overlay to double font sizes (base is ~11pt, doubled to ~22pt)
big_theme <- theme(
  text = element_text(size = 22),
  plot.title = element_text(size = 26, face = "bold"),
  plot.subtitle = element_text(size = 20),
  axis.title = element_text(size = 22),
  axis.text = element_text(size = 18),
  axis.text.x = element_text(size = 16),
  legend.text = element_text(size = 18),
  legend.title = element_text(size = 20),
  strip.text = element_text(size = 20, face = "bold")
)

# ==============================================================================
# Probe Definitions (copied from individual patient scripts)
# ==============================================================================

create_patient_d_probes_local <- function() {
  probes <- data.frame(
    probe_id = c("11q13_gain", "8q_gain", "17q22_23_gain", "1q_gain",
                 "22q12_loss", "9p21_loss", "17p13_loss", "11q24_loss",
                 "12p13_loss", "3p25_loss", "14q24_loss", "16q_loss", "8p_loss",
                 "7q34_gain", "2q34_gain"),
    chr = c("chr11", "chr8", "chr17", "chr1",
            "chr22", "chr9", "chr17", "chr11",
            "chr12", "chr3", "chr14", "chr16", "chr8",
            "chr7", "chr2"),
    start = c(69000000, 88000000, 58000000, 142000000,
              23000000, 20000000, 3600000, 118000000,
              0, 0, 68000000, 46000000, 0,
              100000000, 195000000),
    end = c(77000000, 145000000, 84000000, 250000000,
            51500000, 25000000, 17000000, 135000000,
            15000000, 10000000, 107000000, 90000000, 45000000,
            159345973, 243199373),
    event_type = c(rep("GAIN", 4), rep("LOSS", 9), rep("GAIN", 2)),
    source_genes = c("CCND1;FGF3;FGF4;FGF19", "MYC", "ERBB2;CDK12", "MDM4;DDR2",
                     "CHEK2", "CDKN2A", "TP53", "CHEK1;ATM",
                     "CDKN1B;ETV6", "VHL", "DICER1;AKT1", "CDH1;CTCF", "FGFR1;IDO1",
                     "BRAF", "IDH1"),
    cytoband = c("11q13", "8q21-24", "17q12-23", "1q22-44",
                 "22q12", "9p21", "17p13", "11q24",
                 "12p13", "3p25", "14q24-32", "16q12-24", "8p",
                 "7q34", "2q34"),
    stringsAsFactors = FALSE
  )
  class(probes) <- c("spatialCNV_probes", "data.frame")
  probes
}

create_patient_a_probes_local <- function() {
  probes <- data.frame(
    probe_id = c("11q13_gain", "1q_gain", "18p11_gain",
                 "8p11_loss", "11q22_24_loss", "9p21_loss", "17q12_loss"),
    chr = c("chr11", "chr1", "chr18", "chr8", "chr11", "chr9", "chr17"),
    start = c(69000000, 142000000, 0, 30000000, 94000000, 20000000, 30000000),
    end = c(77000000, 250000000, 15000000, 45000000, 135000000, 25000000, 40000000),
    event_type = c(rep("GAIN", 3), rep("LOSS", 4)),
    source_genes = c("CCND1;FGF3;FGF4;FGF19;PAK1;RSF1", "MDM4;DDR2;RIT1;NTRK1;AKT3;H3F3A",
                     "YES1;TYMS", "FGFR1;IDO1;IDO2", "ATM;MRE11;CHEK1", "CDKN2A", "RAD51D"),
    cytoband = c("11q13", "1q22-44", "18p11", "8p11-12", "11q22-24", "9p21", "17q12"),
    stringsAsFactors = FALSE
  )
  class(probes) <- c("spatialCNV_probes", "data.frame")
  probes
}

create_patient_b_probes_local <- function() {
  probes <- data.frame(
    probe_id = c("8q_gain", "3q_gain", "17q_gain", "13q14_loss", "17p13_loss"),
    chr = c("chr8", "chr3", "chr17", "chr13", "chr17"),
    start = c(88000000, 140000000, 58000000, 44000000, 3600000),
    end = c(145000000, 190000000, 84000000, 55000000, 17000000),
    event_type = c(rep("GAIN", 3), rep("LOSS", 2)),
    source_genes = c("MYC;RNF139", "PIK3CB;ATR", "PRKAR1A;PRKCA", "RB1", "TP53;MAP2K4"),
    cytoband = c("8q21-24", "3q26-29", "17q22-25", "13q14", "17p13"),
    stringsAsFactors = FALSE
  )
  class(probes) <- c("spatialCNV_probes", "data.frame")
  probes
}

create_patient_c_probes_local <- function() {
  probes <- data.frame(
    probe_id = c("11q13_gain", "1q_gain", "8q_gain", "3q_gain", "17q_gain",
                 "9p21_loss", "9q34_loss", "13q_loss", "6q25_loss"),
    chr = c("chr11", "chr1", "chr8", "chr3", "chr17",
            "chr9", "chr9", "chr13", "chr6"),
    start = c(69000000, 142000000, 88000000, 140000000, 58000000,
              20000000, 127000000, 20000000, 135000000),
    end = c(77000000, 250000000, 145000000, 190000000, 84000000,
            25000000, 137000000, 55000000, 165000000),
    event_type = c(rep("GAIN", 5), rep("LOSS", 4)),
    source_genes = c("CCND1", "MDM4;DDR2", "MYC", "PIK3CB;ATR", "PRKAR1A;PRKCA",
                     "CDKN2A;CDKN2B;MTAP", "TSC1", "BRCA2", "ESR1"),
    cytoband = c("11q13", "1q22-44", "8q21-24", "3q26-29", "17q22-25",
                 "9p21", "9q34", "13q12-14", "6q25"),
    stringsAsFactors = FALSE
  )
  class(probes) <- c("spatialCNV_probes", "data.frame")
  probes
}

# ==============================================================================
# Helper: large-font heatmap (pheatmap with doubled fontsize)
# ==============================================================================

make_large_heatmap <- function(scores, classification, filename, max_cells = 4000) {

  score_mat <- scores$scores
  n_cells <- nrow(score_mat)

  # Subsample with stratification
  if (n_cells > max_cells) {
    labels <- classification$labels
    n_per_class <- max_cells / 2
    cnv_idx <- which(labels == "CNV_altered")
    diploid_idx <- which(labels == "diploid")
    if (length(cnv_idx) > n_per_class) cnv_idx <- sample(cnv_idx, n_per_class)
    if (length(diploid_idx) > n_per_class) diploid_idx <- sample(diploid_idx, n_per_class)
    keep_idx <- c(cnv_idx, diploid_idx)
    score_mat <- score_mat[keep_idx, , drop = FALSE]
  }

  # Order probes by event type then chromosome
  probes <- scores$probes
  chr_order <- c(paste0("chr", 1:22), "chrX", "chrY")
  probes$chr_num <- match(probes$chr, chr_order)
  probes$event_order <- ifelse(probes$event_type == "GAIN", 1, 2)
  probe_order <- order(probes$event_order, probes$chr_num, probes$start)
  score_mat <- score_mat[, probe_order, drop = FALSE]

  # Order cells by classification
  cell_ids <- rownames(score_mat)
  cell_labels <- as.character(classification$labels[cell_ids])
  cnv_idx <- sample(which(cell_labels == "CNV_altered"))
  diploid_idx <- sample(which(cell_labels == "diploid"))
  score_mat <- score_mat[c(cnv_idx, diploid_idx), , drop = FALSE]

  # Cap values
  score_mat[score_mat > 3] <- 3
  score_mat[score_mat < -3] <- -3

  # Annotations
  annotation_row <- data.frame(
    Classification = as.character(classification$labels[rownames(score_mat)]),
    row.names = rownames(score_mat)
  )
  annotation_col <- data.frame(
    `CNV Type` = probes$event_type[probe_order],
    row.names = colnames(score_mat),
    check.names = FALSE
  )

  colors <- grDevices::colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(100)
  ann_colors <- list(
    Classification = c("CNV_altered" = "#E41A1C", "diploid" = "#377EB8"),
    `CNV Type` = c("GAIN" = "#E41A1C", "LOSS" = "#377EB8", "UNKNOWN" = "#999999")
  )

  # Gaps
  n_cnv <- sum(as.character(classification$labels[rownames(score_mat)]) == "CNV_altered")
  gaps_row <- if (n_cnv > 0 && n_cnv < nrow(score_mat)) n_cnv else NULL
  probe_events <- probes$event_type[probe_order]
  n_gain <- sum(probe_events == "GAIN")
  gaps_col <- if (n_gain > 0 && n_gain < length(probe_events)) n_gain else NULL

  # Create heatmap with DOUBLED font sizes
  grDevices::pdf(filename, width = 14, height = 12)
  pheatmap::pheatmap(
    score_mat,
    color = colors,
    breaks = seq(-3, 3, length.out = 101),
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    show_rownames = FALSE,
    show_colnames = TRUE,
    annotation_row = annotation_row,
    annotation_col = annotation_col,
    annotation_colors = ann_colors,
    gaps_row = gaps_row,
    gaps_col = gaps_col,
    fontsize = 20,         # doubled from default 10
    fontsize_col = 16,     # doubled from default 8
    fontsize_row = 16,     # doubled
    main = "CNV Probe Z-Scores"
  )
  grDevices::dev.off()
  message(sprintf("  Saved: %s", filename))
}

# ==============================================================================
# Load Data
# ==============================================================================

message("\nLoading Seurat object...")
seurat_obj <- readRDS(seurat_path)
gene_coords <- load_gene_coordinates(gene_order_path)

patients <- list(
  list(name = "D", subset_expr = "Patient_D",
       create_probes = create_patient_d_probes_local,
       title = "Genome-Wide CNV Profile - Patient D"),
  list(name = "A", subset_expr = "Patient_A",
       create_probes = create_patient_a_probes_local,
       title = "Genome-Wide CNV Profile - Patient A"),
  list(name = "B", subset_expr = "Patient_B",
       create_probes = create_patient_b_probes_local,
       title = "Genome-Wide CNV Profile - Patient B"),
  list(name = "C", subset_expr = "Patient_C",
       create_probes = create_patient_c_probes_local,
       title = "Genome-Wide CNV Profile - Patient C")
)

# ==============================================================================
# Process Each Patient
# ==============================================================================

for (pat in patients) {
  message(sprintf("\n%s", paste(rep("=", 70), collapse = "")))
  message(sprintf("Patient %s - Large Font Plots", pat$name))
  message(paste(rep("=", 70), collapse = ""))

  # Subset
  seurat_pat <- subset(seurat_obj, Patient == pat$subset_expr)
  message(sprintf("  Cells: %d", ncol(seurat_pat)))

  # Create probes and score
  probes <- pat$create_probes()
  probes <- map_genes_to_probes(gene_coords, probes)

  non_cancer_types <- setdiff(unique(seurat_pat$Lineage), "Cancer")
  scores <- score_probes(seurat_pat, probes, non_cancer_types, "Lineage")
  stats <- compute_probe_stats(scores, cancer_group = "Cancer")

  validated_probes <- stats$probe_id[stats$validated]
  message(sprintf("  Validated: %s", paste(validated_probes, collapse = ", ")))

  # Classify
  if (length(validated_probes) > 0) {
    classification <- classify_cells(scores, method = "gmm",
                                     features = "validated", stats = stats)
  } else {
    classification <- classify_cells(scores, method = "gmm", features = "all")
  }

  # --- 1. Genome-Wide Plot (large font) ---
  message("  Generating genome-wide plot...")
  cancer_cells <- colnames(seurat_pat)[seurat_pat$Lineage == "Cancer"]
  reference_cells <- colnames(seurat_pat)[seurat_pat$Lineage != "Cancer"]
  log2fc_data <- compute_log2fc(seurat_pat, cancer_cells, reference_cells, gene_coords)

  p_genome <- plot_genome_wide(log2fc_data, probes = probes, stats = stats,
                               title = pat$title)
  # Apply large font theme to both panels
  p_genome[[1]] <- p_genome[[1]] + big_theme +
    theme(axis.title.x = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          axis.line.x = element_blank())
  p_genome[[2]] <- p_genome[[2]] + big_theme

  ggsave(file.path(output_dir, sprintf("Patient%s_GenomeWide.pdf", pat$name)),
         p_genome, width = 16, height = 8)

  # --- 2. Classification Summary (large font) ---
  message("  Generating classification summary...")
  p_summary <- plot_classification_summary(classification, stats)
  # Apply large font to each panel in the patchwork
  for (i in seq_along(p_summary$patches$plots)) {
    p_summary$patches$plots[[i]] <- p_summary$patches$plots[[i]] + big_theme
  }
  p_summary <- p_summary + big_theme &
    theme(plot.title = element_text(size = 28, face = "bold", hjust = 0.5))

  ggsave(file.path(output_dir, sprintf("Patient%s_ClassificationSummary.pdf", pat$name)),
         p_summary, width = 16, height = 12)

  # --- 3. Heatmap (large font) ---
  message("  Generating heatmap...")
  make_large_heatmap(scores, classification,
                     filename = file.path(output_dir,
                                          sprintf("Patient%s_CNV_Heatmap.pdf", pat$name)))

  message(sprintf("  Done with Patient %s", pat$name))
}

message(sprintf("\n\nAll large-font plots saved to: %s", output_dir))
