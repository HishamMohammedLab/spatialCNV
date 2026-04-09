# Run spatialCNV on Patient B (timepoints: Bx1, Bx4)
#
# Genetics report source: Table 1 All_Patients_Genetic_Data.xlsx
# Author: Hisham Mohammed
# Date: 2026-02-07

library(Seurat)
library(dplyr)
library(ggplot2)
devtools::load_all("~/Desktop/Spatial CosmX project/spatialCNV")

# ==============================================================================
# Patient B Probe Definitions (from genetics report)
# ==============================================================================
#
# BX1: MYC amp (CN=8.5), RB1 loss (CN=0.96)
# BX4: MYC gain (CN=5.3), RNF139 gain (CN=5.3, 8q near MYC),
#       PIK3CB gain (CN=5, 3q), ATR gain (CN=5, 3q),
#       PRKAR1A gain (CN=6.2, 17q), PRKCA gain (CN=6.2, 17q),
#       TP53 loss (CN=1, 17p), MAP2K4 loss (CN=1, 17p)
#
# Recurrent: MYC/8q gain (Bx1+Bx4)

create_patient_b_probes <- function() {
  probes <- data.frame(
    probe_id = c(
      # GAIN probes
      "8q_gain",       # MYC/RNF139 - recurrent Bx1+Bx4 (high CN)
      "3q_gain",       # PIK3CB/ATR - Bx4
      "17q_gain",      # PRKAR1A/PRKCA - Bx4
      # LOSS probes
      "13q14_loss",    # RB1 - Bx1
      "17p13_loss"     # TP53/MAP2K4 - Bx4
    ),
    chr = c(
      "chr8", "chr3", "chr17",
      "chr13", "chr17"
    ),
    start = c(
      # GAIN
      88000000,    # 8q21-qter (MYC at 127M, broad 8q arm gain)
      140000000,   # 3q26-29 (ATR at 142M, PIK3CB at 138M)
      58000000,    # 17q22-25 (PRKAR1A, PRKCA region)
      # LOSS
      44000000,    # 13q14 (RB1 at 48M)
      3600000      # 17p13 (TP53 at 7.6M, upstream genes)
    ),
    end = c(
      # GAIN
      145000000,   # 8q arm
      190000000,   # 3q arm
      84000000,    # 17q25
      # LOSS
      55000000,    # 13q14
      17000000     # 17p13-p11
    ),
    event_type = c(
      rep("GAIN", 3),
      rep("LOSS", 2)
    ),
    source_genes = c(
      "MYC;RNF139",
      "PIK3CB;ATR",
      "PRKAR1A;PRKCA",
      "RB1",
      "TP53;MAP2K4"
    ),
    cytoband = c(
      "8q21-24", "3q26-29", "17q22-25",
      "13q14", "17p13"
    ),
    stringsAsFactors = FALSE
  )
  class(probes) <- c("spatialCNV_probes", "data.frame")
  probes
}

# ==============================================================================
# Setup
# ==============================================================================

seurat_path <- "~/Topic_UMAP_Publication/LR_Analysis/Epithelial_Analysis/SMMART_with_Lineage.rds"
gene_order_path <- "~/PatientD_Metacell_inferCNV/gene_order.txt"
output_dir <- "~/Desktop/Spatial CosmX project/New Figures for paper/CNV_spatialCNV_Package/PatientB/"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

message("\n")
message(paste(rep("=", 70), collapse = ""))
message("spatialCNV - Patient B Analysis")
message(paste(rep("=", 70), collapse = ""))

# ==============================================================================
# Step 1: Load Data
# ==============================================================================

message("\nStep 1: Loading data...")
seurat_obj <- readRDS(seurat_path)
seurat_B <- subset(seurat_obj, Patient == "Patient_B")
rm(seurat_obj); gc()

message(sprintf("  Total cells: %d", ncol(seurat_B)))
message(sprintf("  Timepoints: %s", paste(unique(seurat_B$Timepoint), collapse = ", ")))
message(sprintf("  Cancer cells: %d", sum(seurat_B$Lineage == "Cancer")))
message(sprintf("  Non-cancer cells: %d", sum(seurat_B$Lineage != "Cancer")))

# ==============================================================================
# Step 2: Create Probes and Map Genes
# ==============================================================================

message("\nStep 2: Creating probes and mapping genes...")

gene_coords <- load_gene_coordinates(gene_order_path)
probes <- create_patient_b_probes()
probes <- map_genes_to_probes(gene_coords, probes)

message("\n  Probe Summary:")
print(get_probe_summary(probes))

message("\n--- Genes in Each Probe ---")
print_probe_genes(probes)

gene_df <- print_probe_genes(probes, return_df = TRUE)
write.csv(gene_df, file.path(output_dir, "PatientB_ProbeGenes.csv"), row.names = FALSE)

# ==============================================================================
# Step 3: Score Probes
# ==============================================================================

message("\nStep 3: Scoring probes...")

non_cancer_types <- setdiff(unique(seurat_B$Lineage), "Cancer")
message(sprintf("  Reference cell types: %s", paste(non_cancer_types, collapse = ", ")))

scores <- score_probes(
  seurat_obj = seurat_B,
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
message(sprintf("\n  Validated probes (%d): %s",
                length(validated_probes), paste(validated_probes, collapse = ", ")))

# ==============================================================================
# Step 5: Classify Cells
# ==============================================================================

message("\nStep 5: Classifying cells...")

if (length(validated_probes) > 0) {
  classification <- classify_cells(scores, method = "gmm",
                                   features = "validated", stats = stats)
} else {
  message("  No validated probes - using all GAIN probes")
  classification <- classify_cells(scores, method = "gmm", features = "all")
}

message(sprintf("  CNV-altered: %d cells", sum(classification$labels == "CNV_altered")))
message(sprintf("  Diploid: %d cells", sum(classification$labels == "diploid")))

# ==============================================================================
# Step 6: Evaluate Classification
# ==============================================================================

message("\nStep 6: Evaluating classification...")

eval_results <- compare_to_celltype(classification, seurat_B,
                                     cell_type_col = "Lineage",
                                     cancer_types = "Cancer")
message("\n  Classification Performance:")
print_evaluation(eval_results)

# ==============================================================================
# Step 7: Generate Visualizations
# ==============================================================================

message("\nStep 7: Generating visualizations...")

# Probe comparison violin plots
message("  - Probe comparison...")
p_probes <- plot_probe_comparison(scores, max_cells = 2000)
ggsave(file.path(output_dir, "PatientB_ProbeComparison.pdf"),
       p_probes, width = 12, height = 10)

# Classification summary
message("  - Classification summary...")
p_summary <- plot_classification_summary(classification, stats)
ggsave(file.path(output_dir, "PatientB_ClassificationSummary.pdf"),
       p_summary, width = 12, height = 10)

# Spatial projection - classification (faceted by Timepoint)
message("  - Spatial projection (classification)...")
p_spatial_class <- plot_spatial_cnv(seurat_B, classification = classification,
                                    feature = "classification",
                                    facet_col = "Timepoint")
ggsave(file.path(output_dir, "PatientB_Spatial_Classification.pdf"),
       p_spatial_class, width = 14, height = 6)

# Spatial projection - CNV burden (faceted by Timepoint)
message("  - Spatial projection (burden)...")
p_spatial_burden <- plot_spatial_cnv(seurat_B, classification = classification,
                                     feature = "cnv_burden",
                                     facet_col = "Timepoint")
ggsave(file.path(output_dir, "PatientB_Spatial_CNVBurden.pdf"),
       p_spatial_burden, width = 14, height = 6)

# Spatial projection - individual probes (faceted by Timepoint)
message("  - Spatial projection (individual probes)...")
for (probe in validated_probes) {
  p_probe <- plot_spatial_cnv(seurat_B, scores = scores, feature = probe,
                               facet_col = "Timepoint")
  ggsave(file.path(output_dir, sprintf("PatientB_Spatial_%s.pdf", probe)),
         p_probe, width = 14, height = 6)
}

# Heatmap
message("  - CNV heatmap...")
plot_cnv_heatmap(scores, classification, max_cells = 4000,
                 filename = file.path(output_dir, "PatientB_CNV_Heatmap.pdf"),
                 width = 12, height = 10)

# Genome-wide two-track plot
message("  - Genome-wide plot...")
cancer_cells <- colnames(seurat_B)[seurat_B$Lineage == "Cancer"]
reference_cells <- colnames(seurat_B)[seurat_B$Lineage != "Cancer"]
log2fc_data <- compute_log2fc(seurat_B,
                               cancer_cells = cancer_cells,
                               reference_cells = reference_cells,
                               gene_coords = gene_coords)
p_genome <- plot_genome_wide(log2fc_data, probes = probes, stats = stats,
                             title = "Genome-Wide CNV Profile - Patient B")
ggsave(file.path(output_dir, "PatientB_GenomeWide.pdf"),
       p_genome, width = 14, height = 7)

# ==============================================================================
# Step 8: Export Data
# ==============================================================================

message("\nStep 8: Exporting data...")

export_cnv_data(scores, classification, output_dir = output_dir, prefix = "PatientB")
export_classification(classification, file.path(output_dir, "PatientB_Classification.csv"))
export_celltype_stats(scores, file.path(output_dir, "PatientB_CellType_ProbeStats.csv"))

# ==============================================================================
# Summary
# ==============================================================================

message("\n")
message(paste(rep("=", 70), collapse = ""))
message("Patient B Summary")
message(paste(rep("=", 70), collapse = ""))
message(sprintf("  Total cells: %d", ncol(seurat_B)))
message(sprintf("  Timepoints: %s", paste(unique(seurat_B$Timepoint), collapse = ", ")))
message(sprintf("  Validated probes: %s", paste(validated_probes, collapse = ", ")))
message(sprintf("  Accuracy: %.1f%%", eval_results$accuracy * 100))
message(sprintf("  Sensitivity: %.1f%%", eval_results$sensitivity * 100))
message(sprintf("  Specificity: %.1f%%", eval_results$specificity * 100))
message(sprintf("  Cohen's d: %.2f", eval_results$separation))
message(sprintf("\n  Output saved to: %s", output_dir))

# Save summary
summary_data <- list(
  patient = "Patient_B",
  n_cells = ncol(seurat_B),
  n_cancer = sum(seurat_B$Lineage == "Cancer"),
  timepoints = unique(seurat_B$Timepoint),
  validated_probes = validated_probes,
  accuracy = eval_results$accuracy,
  sensitivity = eval_results$sensitivity,
  specificity = eval_results$specificity,
  cohens_d = eval_results$separation,
  probe_stats = stats
)
saveRDS(summary_data, file.path(output_dir, "PatientB_Summary.rds"))
