# Run spatialCNV Package on Patient D and Compare to Previous Results
#
# This script validates that the new spatialCNV package produces consistent
# results with the original analysis scripts.
#
# Author: Hisham Mohammed
# Date: 2026-02-06

# ==============================================================================
# Setup
# ==============================================================================

library(Seurat)
library(dplyr)
library(ggplot2)

# Load spatialCNV package
devtools::load_all("~/Desktop/Spatial CosmX project/spatialCNV")

# Paths
seurat_path <- "~/Topic_UMAP_Publication/LR_Analysis/Epithelial_Analysis/SMMART_with_Lineage.rds"
gene_order_path <- "~/PatientD_Metacell_inferCNV/gene_order.txt"

# Output directories
new_output_dir <- "~/Desktop/Spatial CosmX project/New Figures for paper/CNV_spatialCNV_Package/"
old_output_dir <- "~/Desktop/Spatial CosmX project/New Figures for paper/CNV_Analysis_PatientD/"

dir.create(new_output_dir, showWarnings = FALSE, recursive = TRUE)

message("\n")
message("=" %>% rep(70) %>% paste(collapse = ""))
message("spatialCNV Package Validation - Patient D Bx3")
message("=" %>% rep(70) %>% paste(collapse = ""))
message("\n")

# ==============================================================================
# Step 1: Load Data
# ==============================================================================

message("Step 1: Loading Patient D Bx3 data...")

seurat_obj <- readRDS(seurat_path)
seurat_bx3 <- subset(seurat_obj, Patient == "Patient_D" & Timepoint == "Bx3")
rm(seurat_obj); gc()

message(sprintf("  Loaded %d cells", ncol(seurat_bx3)))
message(sprintf("  Cancer cells: %d", sum(seurat_bx3$Lineage == "Cancer")))
message(sprintf("  Non-cancer cells: %d", sum(seurat_bx3$Lineage != "Cancer")))

# ==============================================================================
# Step 2: Create Probes and Map Genes
# ==============================================================================

message("\nStep 2: Creating probes and mapping genes...")

# Load gene coordinates
gene_coords <- load_gene_coordinates(gene_order_path)
message(sprintf("  Loaded %d gene coordinates", nrow(gene_coords)))

# Create Patient D probes
probes <- create_patient_d_probes()
message(sprintf("  Created %d probes from genetics report", nrow(probes)))

# Map genes to probes
probes <- map_genes_to_probes(gene_coords, probes)

# Print probe summary
probe_summary <- get_probe_summary(probes)
message("\n  Probe Summary:")
print(probe_summary)

# Print all genes in each probe
message("\n--- Genes in Each Probe ---")
print_probe_genes(probes)

# Also save as CSV for reference
gene_df <- print_probe_genes(probes, return_df = TRUE)
write.csv(gene_df, file.path(new_output_dir, "PatientD_Bx3_ProbeGenes.csv"), row.names = FALSE)

# ==============================================================================
# Step 3: Score Probes
# ==============================================================================

message("\nStep 3: Scoring probes...")

# Get non-cancer cell types as reference
non_cancer_types <- setdiff(unique(seurat_bx3$Lineage), "Cancer")
message(sprintf("  Reference cell types: %s", paste(non_cancer_types, collapse = ", ")))

# Score probes
scores <- score_probes(
  seurat_obj = seurat_bx3,
  probes = probes,
  reference_group = non_cancer_types,
  group_col = "Lineage"
)

message(sprintf("  Scored %d cells across %d probes", nrow(scores$scores), ncol(scores$scores)))

# ==============================================================================
# Step 4: Compute Probe Statistics
# ==============================================================================

message("\nStep 4: Computing probe statistics...")

stats <- compute_probe_stats(scores, cancer_group = "Cancer")

message("\n  Probe Statistics:")
print(stats[, c("probe_id", "event_type", "n_genes", "effect_size", "p_adj", "validated")])

validated_probes <- stats$probe_id[stats$validated]
message(sprintf("\n  Validated probes (%d): %s", length(validated_probes), paste(validated_probes, collapse = ", ")))

# ==============================================================================
# Step 5: Classify Cells
# ==============================================================================

message("\nStep 5: Classifying cells...")

classification <- classify_cells(
  scores,
  method = "gmm",
  features = "validated",
  stats = stats
)

message(sprintf("  CNV-altered: %d cells", sum(classification$labels == "cnv_altered")))
message(sprintf("  Diploid: %d cells", sum(classification$labels == "diploid")))

# ==============================================================================
# Step 6: Evaluate Classification
# ==============================================================================

message("\nStep 6: Evaluating classification...")

eval_results <- compare_to_celltype(
  classification,
  seurat_bx3,
  cell_type_col = "Lineage",
  cancer_types = "Cancer"
)

message("\n  Classification Performance:")
print_evaluation(eval_results)

# ==============================================================================
# Step 7: Generate Visualizations
# ==============================================================================

message("\nStep 7: Generating visualizations...")

# Probe comparison violin plots
message("  - Probe comparison...")
p_probes <- plot_probe_comparison(scores, max_cells = 2000)
ggsave(file.path(new_output_dir, "PatientD_Bx3_ProbeComparison.pdf"),
       p_probes, width = 12, height = 10)

# Classification summary
message("  - Classification summary...")
p_summary <- plot_classification_summary(classification, stats)
ggsave(file.path(new_output_dir, "PatientD_Bx3_ClassificationSummary.pdf"),
       p_summary, width = 12, height = 10)

# Spatial projection - classification (using new smaller point size default)
message("  - Spatial projection (classification)...")
p_spatial_class <- plot_spatial_cnv(
  seurat_bx3,
  classification = classification,
  feature = "classification"
)
ggsave(file.path(new_output_dir, "PatientD_Bx3_Spatial_Classification.pdf"),
       p_spatial_class, width = 8, height = 6)

# Spatial projection - CNV burden
message("  - Spatial projection (burden)...")
p_spatial_burden <- plot_spatial_cnv(
  seurat_bx3,
  classification = classification,
  feature = "cnv_burden"
)
ggsave(file.path(new_output_dir, "PatientD_Bx3_Spatial_CNVBurden.pdf"),
       p_spatial_burden, width = 8, height = 6)

# Spatial projection - individual probes
message("  - Spatial projection (individual probes)...")
for (probe in validated_probes) {
  p_probe <- plot_spatial_cnv(
    seurat_bx3,
    scores = scores,
    feature = probe  # probe_id is passed as feature directly
  )
  ggsave(file.path(new_output_dir, sprintf("PatientD_Bx3_Spatial_%s.pdf", probe)),
         p_probe, width = 8, height = 6)
}

# Heatmap
message("  - CNV heatmap...")
plot_cnv_heatmap(
  scores,
  classification,
  max_cells = 4000,
  filename = file.path(new_output_dir, "PatientD_Bx3_CNV_Heatmap.pdf"),
  width = 12,
  height = 10
)

# Genome-wide plot
message("  - Genome-wide plot...")
cancer_cells <- colnames(seurat_bx3)[seurat_bx3$Lineage == "Cancer"]
reference_cells <- colnames(seurat_bx3)[seurat_bx3$Lineage != "Cancer"]
log2fc_data <- compute_log2fc(seurat_bx3,
                               cancer_cells = cancer_cells,
                               reference_cells = reference_cells,
                               gene_coords = gene_coords)
p_genome <- plot_genome_wide(log2fc_data, probes = probes, stats = stats,
                             title = "Genome-Wide CNV Profile - Patient D Bx3")
ggsave(file.path(new_output_dir, "PatientD_Bx3_GenomeWide.pdf"),
       p_genome, width = 14, height = 7)

# ==============================================================================
# Step 8: Export Data
# ==============================================================================

message("\nStep 8: Exporting data...")

# Export all formats
export_cnv_data(
  scores,
  classification,
  output_dir = new_output_dir,
  prefix = "PatientD_Bx3"
)

# Export classification
export_classification(
  classification,
  file.path(new_output_dir, "PatientD_Bx3_Classification.csv")
)

# Export cell type stats
export_celltype_stats(
  scores,
  file.path(new_output_dir, "PatientD_Bx3_CellType_ProbeStats.csv")
)

# ==============================================================================
# Step 9: Compare with Previous Results
# ==============================================================================

message("\n")
message("=" %>% rep(70) %>% paste(collapse = ""))
message("Comparison with Previous Results")
message("=" %>% rep(70) %>% paste(collapse = ""))
message("\n")

# Load previous probe stats
old_probe_stats <- read.csv(file.path(old_output_dir, "PatientD_Bx3_OptimizedProbe_Stats.csv"))
message("Previous probe statistics loaded.")

# Load previous cell type stats
old_celltype_stats <- read.csv(file.path(old_output_dir, "PatientD_Bx3_CNV_CellType_Stats.csv"))
message("Previous cell type statistics loaded.")

# Compare probe-level results
message("\n--- Probe-Level Comparison ---\n")

# Match probes between old and new
comparison_df <- data.frame(
  probe_id = stats$probe_id,
  new_effect_size = round(stats$effect_size, 3),
  new_validated = stats$validated,
  stringsAsFactors = FALSE
)

# Try to match with old results
if ("probe_id" %in% colnames(old_probe_stats)) {
  old_matched <- old_probe_stats[match(comparison_df$probe_id, old_probe_stats$probe_id), ]
  if ("effect_size" %in% colnames(old_matched)) {
    comparison_df$old_effect_size <- round(old_matched$effect_size, 3)
  }
  if ("validated" %in% colnames(old_matched)) {
    comparison_df$old_validated <- old_matched$validated
  }
}

print(comparison_df)

# Compare cell type mean scores
message("\n--- Cell Type Mean Score Comparison ---\n")

new_celltype_stats <- read.csv(file.path(new_output_dir, "PatientD_Bx3_CellType_ProbeStats.csv"))

# Get mean scores for validated probes by cell type
for (probe in validated_probes) {
  message(sprintf("\nProbe: %s", probe))

  new_ct <- new_celltype_stats[new_celltype_stats$probe_id == probe, c("cell_type", "mean_score")]
  colnames(new_ct)[2] <- "new_mean"

  # Try to find in old stats (column names may differ)
  if (probe %in% colnames(old_celltype_stats)) {
    old_means <- aggregate(old_celltype_stats[[probe]],
                           by = list(cell_type = old_celltype_stats$Lineage),
                           FUN = mean, na.rm = TRUE)
    colnames(old_means)[2] <- "old_mean"

    merged <- merge(new_ct, old_means, by = "cell_type", all = TRUE)
    merged$difference <- round(merged$new_mean - merged$old_mean, 4)
    print(merged)
  } else {
    message("  (Probe not found in old results for direct comparison)")
    print(new_ct)
  }
}

# Summary comparison
message("\n--- Summary ---\n")

message("New spatialCNV Package Results:")
message(sprintf("  Total cells: %d", ncol(seurat_bx3)))
message(sprintf("  Validated probes: %s", paste(validated_probes, collapse = ", ")))
message(sprintf("  Accuracy: %.1f%%", eval_results$accuracy * 100))
message(sprintf("  Sensitivity: %.1f%%", eval_results$sensitivity * 100))
message(sprintf("  Specificity: %.1f%%", eval_results$specificity * 100))
message(sprintf("  Cohen's d: %.2f", eval_results$separation))

message("\n")
message(sprintf("Output saved to: %s", new_output_dir))
message("\n")

# Save comparison summary
comparison_summary <- list(
  n_cells = ncol(seurat_bx3),
  n_cancer = sum(seurat_bx3$Lineage == "Cancer"),
  n_reference = sum(seurat_bx3$Lineage != "Cancer"),
  validated_probes = validated_probes,
  accuracy = eval_results$accuracy,
  sensitivity = eval_results$sensitivity,
  specificity = eval_results$specificity,
  cohens_d = eval_results$separation,
  confusion_matrix = eval_results$confusion_matrix
)

saveRDS(comparison_summary, file.path(new_output_dir, "PatientD_Bx3_ValidationSummary.rds"))
message("Validation summary saved.")
