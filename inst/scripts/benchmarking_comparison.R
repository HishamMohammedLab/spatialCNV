# Benchmarking Comparison: spatialCNV vs InferCNV vs CopyKat
#
# This script demonstrates why conventional CNV inference tools fail on
# sparse spatial transcriptomics panels and how spatialCNV addresses this.
#
# Author: Hisham Mohammed
# Date: 2026
#
# ==============================================================================
# Overview
# ==============================================================================
#
# This script provides:
# 1. Conceptual comparison showing why InferCNV/CopyKat fail on sparse panels
# 2. Full spatialCNV pipeline run on Patient D Bx3
# 3. Quantitative evaluation metrics
# 4. Publication-ready comparison figures
#
# ==============================================================================

library(spatialCNV)
library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)

# ==============================================================================
# Configuration
# ==============================================================================

# Paths
seurat_path <- "~/Topic_UMAP_Publication/LR_Analysis/Epithelial_Analysis/SMMART_with_Lineage.rds"
gene_order_path <- "~/PatientD_Metacell_inferCNV/gene_order.txt"
output_dir <- "~/Desktop/Spatial CosmX project/New Figures for paper/CNV_Benchmarking/"

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ==============================================================================
# Section 1: Why InferCNV Fails on Sparse Panels
# ==============================================================================

message("\n")
message("=" %>% rep(70) %>% paste(collapse = ""))
message("Section 1: InferCNV Conceptual Analysis")
message("=" %>% rep(70) %>% paste(collapse = ""))
message("\n")

# Load gene coordinates to analyze panel coverage
gene_coords <- load_gene_coordinates(gene_order_path)

message("CosMx Panel Gene Distribution:")
message(sprintf("  Total genes: %d", nrow(gene_coords)))

# Count genes per chromosome
genes_per_chr <- table(gene_coords$chr)
genes_per_chr <- genes_per_chr[order(match(names(genes_per_chr),
                                            c(paste0("chr", 1:22), "chrX", "chrY")))]

message("\n  Genes per chromosome:")
for (chr in names(genes_per_chr)) {
  message(sprintf("    %s: %d genes", chr, genes_per_chr[chr]))
}

# InferCNV typically uses windows of 100-200 genes
message("\n")
message("InferCNV Requirements vs CosMx Reality:")
message("  - InferCNV typical window size: 100-200 genes")
message("  - InferCNV minimum for reliable inference: ~50 genes per arm")
message(sprintf("  - CosMx average genes per chromosome: %.1f", mean(genes_per_chr)))
message(sprintf("  - CosMx average genes per chromosome arm: %.1f", mean(genes_per_chr)/2))
message("\n")
message("CONCLUSION: CosMx panel has ~22 genes per chromosome arm on average,")
message("            which is insufficient for InferCNV's sliding window approach.")
message("            InferCNV would produce mostly noise with no detectable CNV signal.")

# ==============================================================================
# InferCNV Setup (Conceptual - DO NOT RUN on sparse data)
# ==============================================================================

message("\n")
message("-" %>% rep(70) %>% paste(collapse = ""))
message("InferCNV Setup (Conceptual - not executed)")
message("-" %>% rep(70) %>% paste(collapse = ""))
message("\n")

infercnv_setup <- '
# This code demonstrates InferCNV setup but WILL FAIL on CosMx data
# due to insufficient genes per chromosome

# library(infercnv)

# Create InferCNV object (would fail at this step)
# infercnv_obj <- CreateInfercnvObject(
#   raw_counts_matrix = GetAssayData(seurat_obj, layer = "counts"),
#   annotations_file = "cell_annotations.txt",
#   gene_order_file = gene_order_path,
#   ref_group_names = c("Fibroblast", "Endothelial", "Immune")
# )

# Run InferCNV (would produce noise/fail)
# infercnv_obj <- infercnv::run(
#   infercnv_obj,
#   cutoff = 0.1,
#   out_dir = "infercnv_output/",
#   cluster_by_groups = TRUE,
#   denoise = TRUE,
#   HMM = TRUE,
#   num_threads = 4
# )

# Expected result: Error or heatmap showing only noise with no clear
# chromosomal patterns due to insufficient gene coverage
'

message("InferCNV would be set up as follows (but fails on sparse panels):")
cat(infercnv_setup)

# ==============================================================================
# Section 2: Why CopyKat Fails Similarly
# ==============================================================================

message("\n")
message("=" %>% rep(70) %>% paste(collapse = ""))
message("Section 2: CopyKat Conceptual Analysis")
message("=" %>% rep(70) %>% paste(collapse = ""))
message("\n")

copykat_setup <- '
# CopyKat also requires dense gene coverage for reliable CNV detection
# It uses a similar sliding window approach

# library(copykat)

# Run CopyKat (would produce unreliable results)
# copykat_results <- copykat(
#   rawmat = as.matrix(GetAssayData(seurat_obj, layer = "counts")),
#   id.type = "S",
#   ngene.chr = 5,  # Minimum genes per chromosome (CopyKat default)
#   win.size = 25,  # Window size (much smaller than InferCNV but still problematic)
#   KS.cut = 0.1,
#   sam.name = "PatientD",
#   n.cores = 4
# )

# Expected result: Poor separation between "aneuploid" and "diploid" cells
# due to noisy CNV estimates from sparse gene coverage
'

message("CopyKat attempts to use smaller windows but still fails:")
message("  - CopyKat minimum window: 25 genes")
message("  - CopyKat requires at least 5 genes per chromosome")
message(sprintf("  - CosMx has %d chromosomes with >= 5 genes",
               sum(genes_per_chr >= 5)))
message(sprintf("  - CosMx has %d chromosomes with < 25 genes",
               sum(genes_per_chr < 25)))
message("\n")
message("CONCLUSION: Even with smaller windows, CopyKat cannot construct")
message("            reliable CNV profiles from the sparse CosMx panel.")

# ==============================================================================
# Section 3: spatialCNV Solution
# ==============================================================================

message("\n")
message("=" %>% rep(70) %>% paste(collapse = ""))
message("Section 3: spatialCNV - Prior Knowledge Approach")
message("=" %>% rep(70) %>% paste(collapse = ""))
message("\n")

# Load Seurat object
message("Loading Patient D Bx3 data...")
seurat_obj <- readRDS(seurat_path)
seurat_bx3 <- subset(seurat_obj, Patient == "Patient_D" & Timepoint == "Bx3")
rm(seurat_obj); gc()

message(sprintf("Loaded %d cells from Patient D Bx3", ncol(seurat_bx3)))
message(sprintf("  Cancer cells: %d", sum(seurat_bx3$Lineage == "Cancer")))
message(sprintf("  Non-cancer cells: %d", sum(seurat_bx3$Lineage != "Cancer")))

# Run spatialCNV pipeline
message("\n--- Running spatialCNV Pipeline ---\n")

# Step 1: Create probes from genetics report
probes <- create_patient_d_probes()
probes <- map_genes_to_probes(gene_coords, probes)

message("\nPatient D Probes:")
print(get_probe_summary(probes))

# Step 2: Score probes
non_cancer_types <- setdiff(unique(seurat_bx3$Lineage), "Cancer")
scores <- score_probes(
  seurat_obj = seurat_bx3,
  probes = probes,
  reference_group = non_cancer_types,
  group_col = "Lineage"
)

# Step 3: Compute statistics
stats <- compute_probe_stats(scores, cancer_group = "Cancer")

message("\n--- Probe Validation Results ---")
message(sprintf("Total probes: %d", nrow(stats)))
message(sprintf("Validated probes: %d", sum(stats$validated)))
message("\nValidated probes:")
print(stats[stats$validated, c("probe_id", "event_type", "effect_size", "p_adj")])

# Step 4: Classify cells
classification <- classify_cells(
  scores,
  method = "gmm",
  features = "validated",
  stats = stats
)

# Step 5: Evaluate
eval_results <- compare_to_celltype(
  classification,
  seurat_bx3,
  cell_type_col = "Lineage",
  cancer_types = "Cancer"
)

message("\n--- Classification Performance ---")
print_evaluation(eval_results)

# ==============================================================================
# Section 4: Generate Comparison Figures
# ==============================================================================

message("\n")
message("=" %>% rep(70) %>% paste(collapse = ""))
message("Section 4: Publication Figures")
message("=" %>% rep(70) %>% paste(collapse = ""))
message("\n")

# Figure A: Probe comparison violin plots
message("Generating probe comparison figure...")
p_probes <- plot_probe_comparison(scores, max_cells = 2000)

ggsave(
  file.path(output_dir, "Fig_ProbeComparison.pdf"),
  p_probes,
  width = 12, height = 10
)

# Figure B: Classification summary
message("Generating classification summary...")
p_summary <- plot_classification_summary(classification, stats)

ggsave(
  file.path(output_dir, "Fig_ClassificationSummary.pdf"),
  p_summary,
  width = 12, height = 10
)

# Figure C: Spatial projection
message("Generating spatial projection...")
p_spatial_class <- plot_spatial_cnv(
  seurat_bx3,
  classification = classification,
  feature = "classification",
  point_size = 0.2
) + labs(title = "spatialCNV Classification")

p_spatial_burden <- plot_spatial_cnv(
  seurat_bx3,
  classification = classification,
  feature = "cnv_burden",
  point_size = 0.2,
  limits = c(-5, 10)
) + labs(title = "CNV Burden Score")

p_spatial <- p_spatial_class | p_spatial_burden

ggsave(
  file.path(output_dir, "Fig_SpatialProjection.pdf"),
  p_spatial,
  width = 14, height = 6
)

# Figure D: Heatmap
message("Generating heatmap...")
plot_cnv_heatmap(
  scores,
  classification,
  max_cells = 4000,
  filename = file.path(output_dir, "Fig_CNV_Heatmap.pdf"),
  width = 12,
  height = 10
)

# ==============================================================================
# Section 5: Quantitative Comparison Table
# ==============================================================================

message("\n")
message("=" %>% rep(70) %>% paste(collapse = ""))
message("Section 5: Method Comparison Summary")
message("=" %>% rep(70) %>% paste(collapse = ""))
message("\n")

comparison_table <- data.frame(
  Method = c("InferCNV", "CopyKat", "spatialCNV"),
  `Genes Required` = c(">100 per window", ">25 per window", "3+ per probe"),
  `CosMx Compatible` = c("No", "No", "Yes"),
  `Prior Knowledge` = c("None", "None", "Genetics report / Literature"),
  `Classification` = c("HMM-based", "KS-test based", "GMM-based"),
  `Spatial Context` = c("No", "No", "Optional KNN smoothing"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

message("Method Comparison:")
print(comparison_table)

# Save comparison table
write.csv(
  comparison_table,
  file.path(output_dir, "Table_MethodComparison.csv"),
  row.names = FALSE
)

# ==============================================================================
# Section 6: Export Results
# ==============================================================================

message("\n")
message("=" %>% rep(70) %>% paste(collapse = ""))
message("Section 6: Export Results")
message("=" %>% rep(70) %>% paste(collapse = ""))
message("\n")

# Export all formats
export_cnv_data(
  scores,
  classification,
  output_dir = output_dir,
  prefix = "PatientD_Bx3_spatialCNV"
)

# Export supplementary probe table
supp_table <- data.frame(
  Probe_ID = stats$probe_id,
  Chromosome = stats$probe_id %>% gsub("_.*", "", .),
  Event_Type = stats$event_type,
  N_Genes = stats$n_genes,
  Mean_Cancer = round(stats$mean_cancer, 3),
  Mean_Reference = round(stats$mean_reference, 3),
  Effect_Size = round(stats$effect_size, 3),
  P_Value = format(stats$p_value, scientific = TRUE, digits = 3),
  P_Adjusted = format(stats$p_adj, scientific = TRUE, digits = 3),
  Validated = stats$validated,
  stringsAsFactors = FALSE
)

write.csv(
  supp_table,
  file.path(output_dir, "Supplementary_Table_Probes.csv"),
  row.names = FALSE
)

message("Supplementary probe table saved.")

# ==============================================================================
# Summary
# ==============================================================================

message("\n")
message("=" %>% rep(70) %>% paste(collapse = ""))
message("Benchmarking Complete")
message("=" %>% rep(70) %>% paste(collapse = ""))
message("\n")

message("Key Findings:")
message(sprintf("  1. CosMx panel has only %d genes across 22 chromosomes", nrow(gene_coords)))
message(sprintf("     (average %.1f genes per chromosome, %.1f per arm)",
               mean(genes_per_chr), mean(genes_per_chr)/2))
message("  2. InferCNV requires ~100-200 genes per window - FAILS on CosMx")
message("  3. CopyKat requires ~25 genes per window - FAILS on CosMx")
message("  4. spatialCNV uses prior knowledge to focus on ~3-50 genes per probe region")
message(sprintf("  5. spatialCNV achieves: Accuracy=%.1f%%, Specificity=%.1f%%, Cohen's d=%.2f",
               eval_results$accuracy * 100,
               eval_results$specificity * 100,
               eval_results$separation))
message("\n")
message(sprintf("Output files saved to: %s", output_dir))
message("\n")
