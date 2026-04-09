# Combined Probe Comparison: Top (validated) probes across all 4 patients
# Large font version
#
# Author: Hisham Mohammed
# Date: 2026-02-07

library(Seurat)
library(dplyr)
library(ggplot2)
devtools::load_all("~/Desktop/Spatial CosmX project/spatialCNV")

# ==============================================================================
# Config
# ==============================================================================

output_dir <- "~/Desktop/Spatial CosmX project/New Figures for paper/CNV_spatialCNV_Package/LargeFont/"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

seurat_path <- "~/Topic_UMAP_Publication/LR_Analysis/Epithelial_Analysis/SMMART_with_Lineage.rds"
gene_order_path <- "~/PatientD_Metacell_inferCNV/gene_order.txt"
max_cells_per_group <- 1500  # per patient per group

# ==============================================================================
# Probe Definitions (same as individual patient scripts)
# ==============================================================================

create_patient_d_probes <- function() {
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
    source_genes = c("CCND1", "MYC", "ERBB2", "MDM4",
                     "CHEK2", "CDKN2A", "TP53", "CHEK1",
                     "CDKN1B", "VHL", "DICER1", "CDH1", "FGFR1",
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

create_patient_a_probes <- function() {
  probes <- data.frame(
    probe_id = c("11q13_gain", "1q_gain", "18p11_gain",
                 "8p11_loss", "11q22_24_loss", "9p21_loss", "17q12_loss"),
    chr = c("chr11", "chr1", "chr18", "chr8", "chr11", "chr9", "chr17"),
    start = c(69000000, 142000000, 0, 30000000, 94000000, 20000000, 30000000),
    end = c(77000000, 250000000, 15000000, 45000000, 135000000, 25000000, 40000000),
    event_type = c(rep("GAIN", 3), rep("LOSS", 4)),
    source_genes = c("CCND1", "MDM4", "YES1", "FGFR1", "ATM", "CDKN2A", "RAD51D"),
    cytoband = c("11q13", "1q22-44", "18p11", "8p11-12", "11q22-24", "9p21", "17q12"),
    stringsAsFactors = FALSE
  )
  class(probes) <- c("spatialCNV_probes", "data.frame")
  probes
}

create_patient_b_probes <- function() {
  probes <- data.frame(
    probe_id = c("8q_gain", "3q_gain", "17q_gain", "13q14_loss", "17p13_loss"),
    chr = c("chr8", "chr3", "chr17", "chr13", "chr17"),
    start = c(88000000, 140000000, 58000000, 44000000, 3600000),
    end = c(145000000, 190000000, 84000000, 55000000, 17000000),
    event_type = c(rep("GAIN", 3), rep("LOSS", 2)),
    source_genes = c("MYC", "PIK3CB", "PRKAR1A", "RB1", "TP53"),
    cytoband = c("8q21-24", "3q26-29", "17q22-25", "13q14", "17p13"),
    stringsAsFactors = FALSE
  )
  class(probes) <- c("spatialCNV_probes", "data.frame")
  probes
}

create_patient_c_probes <- function() {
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
    source_genes = c("CCND1", "MDM4", "MYC", "PIK3CB", "PRKAR1A",
                     "CDKN2A", "TSC1", "BRCA2", "ESR1"),
    cytoband = c("11q13", "1q22-44", "8q21-24", "3q26-29", "17q22-25",
                 "9p21", "9q34", "13q12-14", "6q25"),
    stringsAsFactors = FALSE
  )
  class(probes) <- c("spatialCNV_probes", "data.frame")
  probes
}

# ==============================================================================
# Known validated probes from individual patient analyses
# (hardcoded to match each patient's exact subsetting and results)
# ==============================================================================

validated_probes_per_patient <- list(
  "Patient D" = c("11q13_gain", "8q_gain", "17q22_23_gain"),
  "Patient A" = c("11q13_gain", "1q_gain", "18p11_gain"),
  "Patient B" = c("3q_gain", "17q_gain", "8q_gain"),
  "Patient C" = c("17q_gain", "8q_gain", "1q_gain", "11q13_gain")
)

# ==============================================================================
# Load Data
# ==============================================================================

message("Loading data...")
seurat_obj <- readRDS(seurat_path)
gene_coords <- load_gene_coordinates(gene_order_path)

# NOTE: Patient D uses Bx3 only (matching original analysis);
#       Patients A, B, C use all timepoints.
patients <- list(
  list(name = "Patient D", patient_id = "Patient_D", timepoint = "Bx3",
       create_probes = create_patient_d_probes),
  list(name = "Patient A", patient_id = "Patient_A", timepoint = NULL,
       create_probes = create_patient_a_probes),
  list(name = "Patient B", patient_id = "Patient_B", timepoint = NULL,
       create_probes = create_patient_b_probes),
  list(name = "Patient C", patient_id = "Patient_C", timepoint = NULL,
       create_probes = create_patient_c_probes)
)

# ==============================================================================
# Collect validated probe scores from all patients
# ==============================================================================

all_plot_data <- list()

for (pat in patients) {
  message(sprintf("\nProcessing %s...", pat$name))

  # Subset to patient (and timepoint for Patient D)
  seurat_pat <- subset(seurat_obj, Patient == pat$patient_id)
  if (!is.null(pat$timepoint)) {
    seurat_pat <- subset(seurat_pat, Timepoint == pat$timepoint)
  }
  message(sprintf("  Cells: %d", ncol(seurat_pat)))

  probes <- pat$create_probes()
  probes <- map_genes_to_probes(gene_coords, probes)

  non_cancer_types <- setdiff(unique(seurat_pat$Lineage), "Cancer")
  scores <- score_probes(seurat_pat, probes, non_cancer_types, "Lineage")
  stats <- compute_probe_stats(scores, cancer_group = "Cancer")

  # Use the known validated probes from individual analyses
  validated <- validated_probes_per_patient[[pat$name]]
  message(sprintf("  Validated: %s", paste(validated, collapse = ", ")))

  # Extract scores for validated probes only
  score_mat <- scores$scores[, validated, drop = FALSE]
  is_reference <- scores$metadata$is_reference

  cancer_idx <- which(!is_reference)
  ref_idx <- which(is_reference)

  # Subsample
  if (length(cancer_idx) > max_cells_per_group) {
    cancer_idx <- sample(cancer_idx, max_cells_per_group)
  }
  if (length(ref_idx) > max_cells_per_group) {
    ref_idx <- sample(ref_idx, max_cells_per_group)
  }
  keep_idx <- c(cancer_idx, ref_idx)

  # Build long-format data
  for (probe in validated) {
    effect <- stats$effect_size[stats$probe_id == probe]
    probe_label <- sprintf("%s (d=%.2f)", probe, effect)

    df <- data.frame(
      patient = pat$name,
      probe_id = probe,
      probe_label = probe_label,
      z_score = score_mat[keep_idx, probe],
      group = ifelse(is_reference[keep_idx], "Reference", "Cancer"),
      effect_size = effect,
      stringsAsFactors = FALSE
    )
    all_plot_data[[length(all_plot_data) + 1]] <- df
  }
}

rm(seurat_obj); gc()

plot_df <- do.call(rbind, all_plot_data)

# ==============================================================================
# Order probes by max effect size across patients
# ==============================================================================

probe_order <- plot_df %>%
  group_by(probe_id) %>%
  summarise(max_effect = max(effect_size), .groups = "drop") %>%
  arrange(-max_effect) %>%
  pull(probe_id)

plot_df <- plot_df %>%
  mutate(
    patient = factor(patient, levels = c("Patient A", "Patient B",
                                          "Patient C", "Patient D")),
    probe_id = factor(probe_id, levels = probe_order)
  )

# Effect size labels for annotation (one per patient-probe panel)
effect_labels <- plot_df %>%
  distinct(patient, probe_id, effect_size) %>%
  mutate(label = sprintf("d = %.2f", effect_size))

message(sprintf("\nTotal data points: %d", nrow(plot_df)))
message(sprintf("Unique probes: %d", length(unique(plot_df$probe_id))))
message(sprintf("Patients: %s", paste(unique(plot_df$patient), collapse = ", ")))

# ==============================================================================
# Create Combined Plot
# ==============================================================================

message("\nCreating combined probe comparison plot...")

p <- ggplot(plot_df, aes(x = group, y = z_score, fill = group)) +
  geom_violin(alpha = 0.7, linewidth = 0.5) +
  geom_boxplot(width = 0.2, outlier.shape = NA, alpha = 0.9, linewidth = 0.5) +
  geom_text(data = effect_labels,
            aes(x = 1.5, y = Inf, label = label),
            inherit.aes = FALSE, vjust = 1.5, size = 5, fontface = "italic") +
  facet_grid(patient ~ probe_id, scales = "free_y") +
  scale_fill_manual(values = c("Cancer" = "#E41A1C", "Reference" = "#377EB8")) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  labs(
    x = "",
    y = "Z-Score",
    title = "Validated CNV Probe Scores Across All Patients",
    subtitle = "Cancer vs Reference cells | Probes ordered by max effect size",
    fill = "Group"
  ) +
  theme_minimal(base_size = 22) +
  theme(
    panel.grid = element_blank(),
    strip.text.x = element_text(size = 16, face = "bold", angle = 0),
    strip.text.y = element_text(size = 20, face = "bold"),
    axis.text.x = element_text(size = 18, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 16),
    axis.title.y = element_text(size = 22),
    plot.title = element_text(size = 26, face = "bold"),
    plot.subtitle = element_text(size = 18, color = "gray30"),
    legend.text = element_text(size = 18),
    legend.title = element_text(size = 20),
    legend.position = "bottom",
    panel.border = element_rect(color = "grey80", fill = NA, linewidth = 0.5)
  )

# Determine dimensions based on number of unique probes
n_probes <- length(unique(plot_df$probe_id))
plot_width <- max(16, n_probes * 3)
plot_height <- 16

ggsave(file.path(output_dir, "AllPatients_ProbeComparison.pdf"),
       p, width = plot_width, height = plot_height)

message(sprintf("\nSaved: %s/AllPatients_ProbeComparison.pdf (%.0f x %.0f inches)",
                output_dir, plot_width, plot_height))
message("Done!")
