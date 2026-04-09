# Patient D CNV Analysis - spatialCNV Package Example
#
# This script demonstrates the full spatialCNV workflow using Patient D
# metastatic breast cancer data from the SMMART CosMx study.
#
# Author: Hisham Mohammed
# Date: 2026

# ==============================================================================
# Setup
# ==============================================================================

library(spatialCNV)
library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)

# Paths (update for your system)
seurat_path <- "~/Topic_UMAP_Publication/LR_Analysis/Epithelial_Analysis/SMMART_with_Lineage.rds"
gene_order_path <- "~/PatientD_Metacell_inferCNV/gene_order.txt"
output_dir <- "~/Desktop/Spatial CosmX project/New Figures for paper/CNV_Analysis_PatientD/"

# Create output directory
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ==============================================================================
# Load Data
# ==============================================================================

message("Loading Seurat object...")
seurat_obj <- readRDS(seurat_path)

# Subset to Patient D
seurat_d <- subset(seurat_obj, Patient == "Patient_D")
message(sprintf("Patient D cells: %d", ncol(seurat_d)))

# Check timepoints
table(seurat_d$Timepoint)
# Expected: Bx1, Bx2, Bx3

# Check cell types
table(seurat_d$Lineage)
# Expected: Cancer, Fibroblast, Endothelial, Immune, etc.

# ==============================================================================
# Step 1: Load Gene Coordinates
# ==============================================================================

message("Loading gene coordinates...")
gene_coords <- load_gene_coordinates(gene_order_path)
message(sprintf("Genes with coordinates: %d", nrow(gene_coords)))

# ==============================================================================
# Step 2: Create Probes
# ==============================================================================

message("Creating probes from genetics report...")

# Method A: Guided probes from Patient D genetics report
report_path <- system.file("extdata", "example_genetics_report.csv", package = "spatialCNV")
guided_probes <- create_guided_probes(report_path, gene_coords = gene_coords)
print(guided_probes)

# Method B: Pan-cancer breast cancer probes (for comparison)
pancancer_probes <- create_pancancer_probes("breast")
print(pancancer_probes)

# Combine both probe sets
probes <- combine_probes(guided_probes, pancancer_probes, priority = "guided")
print(probes)

# ==============================================================================
# Step 3: Map Genes to Probes
# ==============================================================================

message("Mapping panel genes to probe regions...")
probes <- map_genes_to_probes(gene_coords, probes)

# Summary of genes per probe
cat("\nGenes per probe:\n")
for (i in seq_len(nrow(probes))) {
  cat(sprintf("  %s: %d genes\n", probes$probe_id[i], probes$n_genes[i]))
}

# ==============================================================================
# Step 4: Score Probes
# ==============================================================================

message("Scoring probes...")

# Define reference group (non-cancer cells)
reference_group <- c("Fibroblast", "Endothelial", "Immune")

# Score for each timepoint
for (bx in c("Bx1", "Bx2", "Bx3")) {
  message(sprintf("\nProcessing %s...", bx))

  seurat_bx <- subset(seurat_d, Timepoint == bx)
  message(sprintf("  Cells: %d", ncol(seurat_bx)))

  scores <- score_probes(
    seurat_obj = seurat_bx,
    probes = probes,
    reference_group = reference_group,
    group_col = "Lineage"
  )

  print(scores)

  # Compute statistics
  stats <- compute_probe_stats(scores, cancer_group = "Cancer", group_col = "Lineage")
  cat("\nProbe validation:\n")
  print(stats[, c("probe_id", "mean_cancer", "mean_reference", "effect_size", "p_adj", "validated")])

  # Save scores for this timepoint
  saveRDS(scores, file.path(output_dir, sprintf("PatientD_%s_scores.rds", bx)))
}

# ==============================================================================
# Step 5: Classification (Bx3 example)
# ==============================================================================

message("\nClassifying cells for Bx3...")

seurat_bx3 <- subset(seurat_d, Timepoint == "Bx3")
scores_bx3 <- readRDS(file.path(output_dir, "PatientD_Bx3_scores.rds"))

# GMM classification
classification <- classify_cells(scores_bx3, method = "gmm")
print(classification)

# Compare to known cell type annotations
evaluate_classification(
  classification,
  ground_truth = ifelse(seurat_bx3$Lineage == "Cancer", "CNV-altered", "diploid")
)

# ==============================================================================
# Step 6: Visualization
# ==============================================================================

message("\nGenerating visualizations...")

# Heatmap
pdf(file.path(output_dir, "PatientD_Bx3_CNV_Heatmap.pdf"), width = 12, height = 8)
plot_cnv_heatmap(scores_bx3, classification, max_cells = 4000)
dev.off()

# Genome-wide plot
cancer_cells <- colnames(seurat_bx3)[seurat_bx3$Lineage == "Cancer"]
ref_cells <- colnames(seurat_bx3)[seurat_bx3$Lineage %in% reference_group]
log2fc <- compute_log2fc(seurat_bx3, cancer_cells, ref_cells, gene_coords)

p_genome <- plot_genome_wide(log2fc, probes)
ggsave(file.path(output_dir, "PatientD_Bx3_GenomeWide.pdf"), p_genome,
       width = 14, height = 4)

# Spatial projection
p_spatial <- plot_spatial_cnv(seurat_bx3, classification = classification,
                               feature = "classification", point_size = 0.3)
ggsave(file.path(output_dir, "PatientD_Bx3_Spatial_Classification.pdf"), p_spatial,
       width = 8, height = 8)

# Classification summary
p_summary <- plot_classification_summary(classification, scores_bx3)
ggsave(file.path(output_dir, "PatientD_Bx3_Classification_Summary.pdf"), p_summary,
       width = 12, height = 8)

# ==============================================================================
# Step 7: Export
# ==============================================================================

message("\nExporting results...")

export_cnv_data(
  scores_bx3,
  classification,
  output_dir = output_dir,
  prefix = "PatientD_Bx3",
  formats = c("csv", "bed", "bedgraph", "seg", "summary")
)

# Add to Seurat object
seurat_bx3 <- export_seurat(seurat_bx3, scores_bx3, classification)
saveRDS(seurat_bx3, file.path(output_dir, "PatientD_Bx3_with_CNV.rds"))

# ==============================================================================
# Summary
# ==============================================================================

message("\n========================================")
message("        Analysis Complete!")
message("========================================")
message(sprintf("Output directory: %s", output_dir))
message("Files created:")
message("  - PatientD_Bx*_scores.rds")
message("  - PatientD_Bx3_CNV_Heatmap.pdf")
message("  - PatientD_Bx3_GenomeWide.pdf")
message("  - PatientD_Bx3_Spatial_Classification.pdf")
message("  - PatientD_Bx3_Classification_Summary.pdf")
message("  - PatientD_Bx3.csv/.bed/.bedGraph/.seg")
message("  - PatientD_Bx3_with_CNV.rds")
message("========================================")
