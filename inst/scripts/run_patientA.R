# Run spatialCNV on Patient A (all timepoints: Bx2, Bx3, Bx4)
#
# Genetics report source: Table 1 All_Patients_Genetic_Data.xlsx
# Author: Hisham Mohammed
# Date: 2026-02-06

library(Seurat)
library(dplyr)
library(ggplot2)
devtools::load_all("~/Desktop/Spatial CosmX project/spatialCNV")

# ==============================================================================
# Patient A Probe Definitions (from genetics report)
# ==============================================================================
#
# Recurrent events across biopsies:
#   GAIN: 11q13 (CCND1,FGF3,FGF4,FGF19 - ALL Bx), 1q (MDM4,DDR2 - BX1/2/4),
#         18p11 (YES1,TYMS - BX3/4)
#   LOSS: 8p11 (FGFR1,IDO1 - BX1/2), 11q22-24 (CHEK1,ATM,MRE11 - BX1/2),
#         9p21 (CDKN2A - BX1), 17q12 (RAD51D - BX1)

create_patient_a_probes <- function() {
  probes <- data.frame(
    probe_id = c(
      # GAIN probes
      "11q13_gain",    # CCND1/FGF3/FGF4/FGF19/PAK1/RSF1 - all biopsies
      "1q_gain",       # MDM4/DDR2/AKT3/RIT1 - arm-level
      "18p11_gain",    # YES1/TYMS - BX3/4
      # LOSS probes
      "8p11_loss",     # FGFR1/IDO1/IDO2 - BX1/2
      "11q22_24_loss", # ATM/MRE11/CHEK1 - BX1/2
      "9p21_loss",     # CDKN2A - BX1
      "17q12_loss"     # RAD51D - BX1
    ),
    chr = c(
      "chr11", "chr1", "chr18",
      "chr8", "chr11", "chr9", "chr17"
    ),
    start = c(
      # GAIN
      69000000,   # 11q13
      142000000,  # 1q22-44
      0,          # 18p11
      # LOSS
      30000000,   # 8p11-12
      94000000,   # 11q21-24 (MRE11 through CHEK1)
      20000000,   # 9p21
      30000000    # 17q12
    ),
    end = c(
      # GAIN
      77000000,   # 11q13
      250000000,  # 1q arm
      15000000,   # 18p11
      # LOSS
      45000000,   # 8p
      135000000,  # 11q24
      25000000,   # 9p21
      40000000    # 17q12
    ),
    event_type = c(
      rep("GAIN", 3),
      rep("LOSS", 4)
    ),
    source_genes = c(
      "CCND1;FGF3;FGF4;FGF19;PAK1;RSF1",
      "MDM4;DDR2;RIT1;NTRK1;AKT3;H3F3A",
      "YES1;TYMS",
      "FGFR1;IDO1;IDO2",
      "ATM;MRE11;CHEK1",
      "CDKN2A",
      "RAD51D"
    ),
    cytoband = c(
      "11q13", "1q22-44", "18p11",
      "8p11-12", "11q22-24", "9p21", "17q12"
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
output_dir <- "~/Desktop/Spatial CosmX project/New Figures for paper/CNV_spatialCNV_Package/PatientA/"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

message("\n")
message(paste(rep("=", 70), collapse = ""))
message("spatialCNV - Patient A Analysis")
message(paste(rep("=", 70), collapse = ""))

# ==============================================================================
# Step 1: Load Data
# ==============================================================================

message("\nStep 1: Loading data...")
seurat_obj <- readRDS(seurat_path)
seurat_A <- subset(seurat_obj, Patient == "Patient_A")
rm(seurat_obj); gc()

message(sprintf("  Total cells: %d", ncol(seurat_A)))
message(sprintf("  Timepoints: %s", paste(unique(seurat_A$Timepoint), collapse = ", ")))
message(sprintf("  Cancer cells: %d", sum(seurat_A$Lineage == "Cancer")))
message(sprintf("  Non-cancer cells: %d", sum(seurat_A$Lineage != "Cancer")))

# ==============================================================================
# Step 2: Create Probes and Map Genes
# ==============================================================================

message("\nStep 2: Creating probes and mapping genes...")

gene_coords <- load_gene_coordinates(gene_order_path)
probes <- create_patient_a_probes()
probes <- map_genes_to_probes(gene_coords, probes)

message("\n  Probe Summary:")
print(get_probe_summary(probes))

message("\n--- Genes in Each Probe ---")
print_probe_genes(probes)

gene_df <- print_probe_genes(probes, return_df = TRUE)
write.csv(gene_df, file.path(output_dir, "PatientA_ProbeGenes.csv"), row.names = FALSE)

# ==============================================================================
# Step 3: Score Probes
# ==============================================================================

message("\nStep 3: Scoring probes...")

non_cancer_types <- setdiff(unique(seurat_A$Lineage), "Cancer")
message(sprintf("  Reference cell types: %s", paste(non_cancer_types, collapse = ", ")))

scores <- score_probes(
  seurat_obj = seurat_A,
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

eval_results <- compare_to_celltype(classification, seurat_A,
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
ggsave(file.path(output_dir, "PatientA_ProbeComparison.pdf"),
       p_probes, width = 12, height = 10)

# Classification summary
message("  - Classification summary...")
p_summary <- plot_classification_summary(classification, stats)
ggsave(file.path(output_dir, "PatientA_ClassificationSummary.pdf"),
       p_summary, width = 12, height = 10)

# Spatial projection - classification (faceted by Timepoint)
message("  - Spatial projection (classification)...")
p_spatial_class <- plot_spatial_cnv(seurat_A, classification = classification,
                                    feature = "classification",
                                    facet_col = "Timepoint")
ggsave(file.path(output_dir, "PatientA_Spatial_Classification.pdf"),
       p_spatial_class, width = 18, height = 6)

# Spatial projection - CNV burden (faceted by Timepoint)
message("  - Spatial projection (burden)...")
p_spatial_burden <- plot_spatial_cnv(seurat_A, classification = classification,
                                     feature = "cnv_burden",
                                     facet_col = "Timepoint")
ggsave(file.path(output_dir, "PatientA_Spatial_CNVBurden.pdf"),
       p_spatial_burden, width = 18, height = 6)

# Spatial projection - individual probes (faceted by Timepoint)
message("  - Spatial projection (individual probes)...")
for (probe in validated_probes) {
  p_probe <- plot_spatial_cnv(seurat_A, scores = scores, feature = probe,
                               facet_col = "Timepoint")
  ggsave(file.path(output_dir, sprintf("PatientA_Spatial_%s.pdf", probe)),
         p_probe, width = 18, height = 6)
}

# Heatmap
message("  - CNV heatmap...")
plot_cnv_heatmap(scores, classification, max_cells = 4000,
                 filename = file.path(output_dir, "PatientA_CNV_Heatmap.pdf"),
                 width = 12, height = 10)

# Genome-wide two-track plot
message("  - Genome-wide plot...")
cancer_cells <- colnames(seurat_A)[seurat_A$Lineage == "Cancer"]
reference_cells <- colnames(seurat_A)[seurat_A$Lineage != "Cancer"]
log2fc_data <- compute_log2fc(seurat_A,
                               cancer_cells = cancer_cells,
                               reference_cells = reference_cells,
                               gene_coords = gene_coords)
p_genome <- plot_genome_wide(log2fc_data, probes = probes, stats = stats,
                             title = "Genome-Wide CNV Profile - Patient A")
ggsave(file.path(output_dir, "PatientA_GenomeWide.pdf"),
       p_genome, width = 14, height = 7)

# ==============================================================================
# Step 8: Export Data
# ==============================================================================

message("\nStep 8: Exporting data...")

export_cnv_data(scores, classification, output_dir = output_dir, prefix = "PatientA")
export_classification(classification, file.path(output_dir, "PatientA_Classification.csv"))
export_celltype_stats(scores, file.path(output_dir, "PatientA_CellType_ProbeStats.csv"))

# ==============================================================================
# Summary
# ==============================================================================

message("\n")
message(paste(rep("=", 70), collapse = ""))
message("Patient A Summary")
message(paste(rep("=", 70), collapse = ""))
message(sprintf("  Total cells: %d", ncol(seurat_A)))
message(sprintf("  Timepoints: %s", paste(unique(seurat_A$Timepoint), collapse = ", ")))
message(sprintf("  Validated probes: %s", paste(validated_probes, collapse = ", ")))
message(sprintf("  Accuracy: %.1f%%", eval_results$accuracy * 100))
message(sprintf("  Sensitivity: %.1f%%", eval_results$sensitivity * 100))
message(sprintf("  Specificity: %.1f%%", eval_results$specificity * 100))
message(sprintf("  Cohen's d: %.2f", eval_results$separation))
message(sprintf("\n  Output saved to: %s", output_dir))

# Save summary
summary_data <- list(
  patient = "Patient_A",
  n_cells = ncol(seurat_A),
  n_cancer = sum(seurat_A$Lineage == "Cancer"),
  timepoints = unique(seurat_A$Timepoint),
  validated_probes = validated_probes,
  accuracy = eval_results$accuracy,
  sensitivity = eval_results$sensitivity,
  specificity = eval_results$specificity,
  cohens_d = eval_results$separation,
  probe_stats = stats
)
saveRDS(summary_data, file.path(output_dir, "PatientA_Summary.rds"))
