# Run spatialCNV on Patient C (timepoints: Bx1, Bx2)
#
# Genetics report source: Table 1 All_Patients_Genetic_Data.xlsx
# Note: Report only documents losses for Patient C. Gain probes from
#       other patients (A, B, D) are included to screen for unreported gains.
# Author: Hisham Mohammed
# Date: 2026-02-07

library(Seurat)
library(dplyr)
library(ggplot2)
devtools::load_all("~/Desktop/Spatial CosmX project/spatialCNV")

# ==============================================================================
# Patient C Probe Definitions
# ==============================================================================
#
# REPORTED LOSSES (from genetics):
#   BX1: TSC1 loss (9q34), BRCA2 loss (13q)
#   BX2: CDKN2A/CDKN2B/MTAP loss (9p21, CN=0 homozygous), ESR1 loss (6q25),
#         BRCA2 loss (13q)
#   Recurrent: BRCA2 (Bx1+Bx2), 9p21 region (Bx1 TSC1 + Bx2 CDKN2A)
#
# GAIN PROBES (screened from Patients A, B, D):
#   11q13_gain (A,D), 1q_gain (A), 8q_gain (B,D), 3q_gain (B), 17q_gain (B)

create_patient_c_probes <- function() {
  probes <- data.frame(
    probe_id = c(
      # GAIN probes (from other patients - screen for unreported gains)
      "11q13_gain",    # Patients A, D
      "1q_gain",       # Patient A
      "8q_gain",       # Patients B, D
      "3q_gain",       # Patient B
      "17q_gain",      # Patient B
      # LOSS probes (from Patient C genetics report)
      "9p21_loss",     # CDKN2A/CDKN2B/MTAP - BX2 (CN=0)
      "9q34_loss",     # TSC1 - BX1
      "13q_loss",      # BRCA2 - recurrent BX1+BX2
      "6q25_loss"      # ESR1 - BX2
    ),
    chr = c(
      "chr11", "chr1", "chr8", "chr3", "chr17",
      "chr9", "chr9", "chr13", "chr6"
    ),
    start = c(
      # GAIN (same regions as other patients)
      69000000,    # 11q13 (CCND1 region)
      142000000,   # 1q22-44 (arm-level)
      88000000,    # 8q21-qter (MYC region)
      140000000,   # 3q26-29 (ATR/PIK3CB)
      58000000,    # 17q22-25 (PRKAR1A/PRKCA)
      # LOSS
      20000000,    # 9p21 (CDKN2A at 21.9M, MTAP at 21.8M)
      127000000,   # 9q34 (TSC1 at 132.9M, ABL1 at 130.7M)
      20000000,    # 13q (broad, BRCA2 at 32.3M)
      135000000    # 6q25 (ESR1 at 151.7M)
    ),
    end = c(
      # GAIN
      77000000,    # 11q13
      250000000,   # 1q arm
      145000000,   # 8q arm
      190000000,   # 3q arm
      84000000,    # 17q25
      # LOSS
      25000000,    # 9p21
      137000000,   # 9q34
      55000000,    # 13q14
      165000000    # 6q25-qter
    ),
    event_type = c(
      rep("GAIN", 5),
      rep("LOSS", 4)
    ),
    source_genes = c(
      "CCND1",
      "MDM4;DDR2",
      "MYC",
      "PIK3CB;ATR",
      "PRKAR1A;PRKCA",
      "CDKN2A;CDKN2B;MTAP",
      "TSC1",
      "BRCA2",
      "ESR1"
    ),
    cytoband = c(
      "11q13", "1q22-44", "8q21-24", "3q26-29", "17q22-25",
      "9p21", "9q34", "13q12-14", "6q25"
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
output_dir <- "~/Desktop/Spatial CosmX project/New Figures for paper/CNV_spatialCNV_Package/PatientC/"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

message("\n")
message(paste(rep("=", 70), collapse = ""))
message("spatialCNV - Patient C Analysis")
message(paste(rep("=", 70), collapse = ""))

# ==============================================================================
# Step 1: Load Data
# ==============================================================================

message("\nStep 1: Loading data...")
seurat_obj <- readRDS(seurat_path)
seurat_C <- subset(seurat_obj, Patient == "Patient_C")
rm(seurat_obj); gc()

message(sprintf("  Total cells: %d", ncol(seurat_C)))
message(sprintf("  Timepoints: %s", paste(unique(seurat_C$Timepoint), collapse = ", ")))
message(sprintf("  Cancer cells: %d", sum(seurat_C$Lineage == "Cancer")))
message(sprintf("  Non-cancer cells: %d", sum(seurat_C$Lineage != "Cancer")))

# ==============================================================================
# Step 2: Create Probes and Map Genes
# ==============================================================================

message("\nStep 2: Creating probes and mapping genes...")

gene_coords <- load_gene_coordinates(gene_order_path)
probes <- create_patient_c_probes()
probes <- map_genes_to_probes(gene_coords, probes)

message("\n  Probe Summary:")
print(get_probe_summary(probes))

message("\n--- Genes in Each Probe ---")
print_probe_genes(probes)

gene_df <- print_probe_genes(probes, return_df = TRUE)
write.csv(gene_df, file.path(output_dir, "PatientC_ProbeGenes.csv"), row.names = FALSE)

# ==============================================================================
# Step 3: Score Probes
# ==============================================================================

message("\nStep 3: Scoring probes...")

non_cancer_types <- setdiff(unique(seurat_C$Lineage), "Cancer")
message(sprintf("  Reference cell types: %s", paste(non_cancer_types, collapse = ", ")))

scores <- score_probes(
  seurat_obj = seurat_C,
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
  message("  No validated probes - using all probes")
  classification <- classify_cells(scores, method = "gmm", features = "all")
}

message(sprintf("  CNV-altered: %d cells", sum(classification$labels == "CNV_altered")))
message(sprintf("  Diploid: %d cells", sum(classification$labels == "diploid")))

# ==============================================================================
# Step 6: Evaluate Classification
# ==============================================================================

message("\nStep 6: Evaluating classification...")

eval_results <- compare_to_celltype(classification, seurat_C,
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
ggsave(file.path(output_dir, "PatientC_ProbeComparison.pdf"),
       p_probes, width = 14, height = 12)

# Classification summary
message("  - Classification summary...")
p_summary <- plot_classification_summary(classification, stats)
ggsave(file.path(output_dir, "PatientC_ClassificationSummary.pdf"),
       p_summary, width = 12, height = 10)

# Spatial projection - classification (faceted by Timepoint)
message("  - Spatial projection (classification)...")
p_spatial_class <- plot_spatial_cnv(seurat_C, classification = classification,
                                    feature = "classification",
                                    facet_col = "Timepoint")
ggsave(file.path(output_dir, "PatientC_Spatial_Classification.pdf"),
       p_spatial_class, width = 14, height = 6)

# Spatial projection - CNV burden (faceted by Timepoint)
message("  - Spatial projection (burden)...")
p_spatial_burden <- plot_spatial_cnv(seurat_C, classification = classification,
                                     feature = "cnv_burden",
                                     facet_col = "Timepoint")
ggsave(file.path(output_dir, "PatientC_Spatial_CNVBurden.pdf"),
       p_spatial_burden, width = 14, height = 6)

# Spatial projection - individual validated probes (faceted by Timepoint)
message("  - Spatial projection (individual probes)...")
for (probe in validated_probes) {
  p_probe <- plot_spatial_cnv(seurat_C, scores = scores, feature = probe,
                               facet_col = "Timepoint")
  ggsave(file.path(output_dir, sprintf("PatientC_Spatial_%s.pdf", probe)),
         p_probe, width = 14, height = 6)
}

# Heatmap
message("  - CNV heatmap...")
plot_cnv_heatmap(scores, classification, max_cells = 4000,
                 filename = file.path(output_dir, "PatientC_CNV_Heatmap.pdf"),
                 width = 12, height = 10)

# Genome-wide two-track plot
message("  - Genome-wide plot...")
cancer_cells <- colnames(seurat_C)[seurat_C$Lineage == "Cancer"]
reference_cells <- colnames(seurat_C)[seurat_C$Lineage != "Cancer"]
log2fc_data <- compute_log2fc(seurat_C,
                               cancer_cells = cancer_cells,
                               reference_cells = reference_cells,
                               gene_coords = gene_coords)
p_genome <- plot_genome_wide(log2fc_data, probes = probes, stats = stats,
                             title = "Genome-Wide CNV Profile - Patient C")
ggsave(file.path(output_dir, "PatientC_GenomeWide.pdf"),
       p_genome, width = 14, height = 7)

# ==============================================================================
# Step 8: Export Data
# ==============================================================================

message("\nStep 8: Exporting data...")

export_cnv_data(scores, classification, output_dir = output_dir, prefix = "PatientC")
export_classification(classification, file.path(output_dir, "PatientC_Classification.csv"))
export_celltype_stats(scores, file.path(output_dir, "PatientC_CellType_ProbeStats.csv"))

# ==============================================================================
# Summary
# ==============================================================================

message("\n")
message(paste(rep("=", 70), collapse = ""))
message("Patient C Summary")
message(paste(rep("=", 70), collapse = ""))
message(sprintf("  Total cells: %d", ncol(seurat_C)))
message(sprintf("  Timepoints: %s", paste(unique(seurat_C$Timepoint), collapse = ", ")))
message(sprintf("  Probes tested: %d (5 gain from other patients + 4 reported losses)",
                nrow(probes)))
message(sprintf("  Validated probes: %s", paste(validated_probes, collapse = ", ")))
message(sprintf("  Accuracy: %.1f%%", eval_results$accuracy * 100))
message(sprintf("  Sensitivity: %.1f%%", eval_results$sensitivity * 100))
message(sprintf("  Specificity: %.1f%%", eval_results$specificity * 100))
message(sprintf("  Cohen's d: %.2f", eval_results$separation))
message(sprintf("\n  Output saved to: %s", output_dir))

# Save summary
summary_data <- list(
  patient = "Patient_C",
  n_cells = ncol(seurat_C),
  n_cancer = sum(seurat_C$Lineage == "Cancer"),
  timepoints = unique(seurat_C$Timepoint),
  validated_probes = validated_probes,
  accuracy = eval_results$accuracy,
  sensitivity = eval_results$sensitivity,
  specificity = eval_results$specificity,
  cohens_d = eval_results$separation,
  probe_stats = stats
)
saveRDS(summary_data, file.path(output_dir, "PatientC_Summary.rds"))
