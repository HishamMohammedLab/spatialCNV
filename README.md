# spatialCNV

**Expression-based CNV detection for sparse spatial transcriptomics panels**

[![R Package](https://img.shields.io/badge/R%20Package-0.1.0-blue.svg)](https://github.com/mohammeh/spatialCNV)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

## Overview

spatialCNV enables copy number variation (CNV) detection from targeted spatial transcriptomics platforms (CosMx SMI, MERFISH, Xenium) that profile only 500-1,000 genes. Traditional CNV inference tools (InferCNV, CopyKat, SCEVAN) require thousands of genes per chromosome and fail on these sparse panels.

spatialCNV solves this by using **prior knowledge** from:
- Patient genetics reports (guided mode)
- Recurrent cancer CNV databases (pan-cancer mode)
- Genome-wide tiling with gene filtering (discovery mode)

## Pipeline Workflow

```
┌─────────────────────────────────────────────────────────────────────────┐
│                         spatialCNV Pipeline                              │
├─────────────────────────────────────────────────────────────────────────┤
│                                                                          │
│  ┌──────────────┐    ┌──────────────┐    ┌──────────────┐               │
│  │   Genetics   │    │  Pan-Cancer  │    │   Genome     │               │
│  │   Report     │    │  Database    │    │   Tiling     │               │
│  └──────┬───────┘    └──────┬───────┘    └──────┬───────┘               │
│         │                   │                   │                        │
│         └─────────────┬─────┴───────────────────┘                        │
│                       ▼                                                  │
│              ┌─────────────────┐                                         │
│              │  Define Probes  │  ← Genomic regions with expected CNV    │
│              └────────┬────────┘                                         │
│                       ▼                                                  │
│              ┌─────────────────┐                                         │
│              │   Map Genes     │  ← Assign panel genes to probes         │
│              └────────┬────────┘                                         │
│                       ▼                                                  │
│              ┌─────────────────┐                                         │
│              │  Score Probes   │  ← Z-score vs diploid reference         │
│              └────────┬────────┘                                         │
│                       ▼                                                  │
│              ┌─────────────────┐                                         │
│              │ Classify Cells  │  ← GMM: CNV-altered vs diploid          │
│              └────────┬────────┘                                         │
│                       ▼                                                  │
│         ┌─────────────┴─────────────┐                                    │
│         ▼                           ▼                                    │
│  ┌─────────────┐           ┌─────────────┐                               │
│  │ Visualize   │           │   Export    │                               │
│  │ - Heatmap   │           │ - CSV/BED   │                               │
│  │ - Spatial   │           │ - BedGraph  │                               │
│  │ - Genome    │           │ - SEG/IGV   │                               │
│  └─────────────┘           └─────────────┘                               │
│                                                                          │
└─────────────────────────────────────────────────────────────────────────┘
```

## Installation

```r
# Install from GitHub
devtools::install_github("mohammeh/spatialCNV")

# Or install locally
devtools::install("/path/to/spatialCNV")
```

## Quick Start

```r
library(spatialCNV)

# 1. Create probes from genetics report
probes <- create_guided_probes("genetics_report.csv")

# 2. Map panel genes to probes
gene_coords <- load_gene_coordinates("gene_order.txt")
probes <- map_genes_to_probes(gene_coords, probes)

# 3. Score probes per cell
scores <- score_probes(seurat_obj, probes,
                       reference_group = c("Fibroblast", "Endothelial"),
                       group_col = "cell_type")

# 4. Classify cells as CNV-altered vs diploid
classification <- classify_cells(scores, method = "gmm")

# 5. Visualize and export
plot_spatial_cnv(seurat_obj, classification = classification)
export_cnv_data(scores, classification, output_dir = "results/")
```

## Three Probe Design Modes

### Mode A: Guided (Patient-Specific)
```r
# From genetics report with known CNV events
probes <- create_guided_probes("genetics_report.csv")
```

### Mode B: Pan-Cancer (Literature-Based)
```r
# Use built-in recurrent CNV database
probes <- create_pancancer_probes("breast")
```

### Mode C: Tiling (Discovery)
```r
# Genome-wide bins with minimum gene filter
probes <- create_tiling_probes(bin_size_mb = 50, min_genes = 5)
```

## Key Functions

| Module | Function | Purpose |
|--------|----------|---------|
| Probe Design | `create_guided_probes()` | From genetics report |
| | `create_pancancer_probes()` | From recurrent CNV database |
| | `create_tiling_probes()` | Genome-wide bins |
| Gene Mapping | `map_genes_to_probes()` | Assign panel genes to probes |
| Scoring | `score_probes()` | Z-score normalization |
| | `compute_probe_stats()` | Wilcoxon tests, effect sizes |
| Classification | `classify_cells()` | GMM, k-means, or threshold |
| | `evaluate_classification()` | Performance metrics |
| Visualization | `plot_cnv_heatmap()` | Pheatmap with annotations |
| | `plot_spatial_cnv()` | Spatial projection |
| | `plot_genome_wide()` | Chromosome-wide log2FC |
| | `plot_classification_summary()` | Multi-panel summary |
| Export | `export_cnv_data()` | CSV, BED, BedGraph, SEG |
| | `export_seurat()` | Add results to Seurat object |

## Example: Patient D Breast Cancer

```r
# Load Patient D CosMx data
seurat_obj <- readRDS("SMMART_with_Lineage.rds")
seurat_bx3 <- subset(seurat_obj, Patient == "Patient_D" & Timepoint == "Bx3")

# Create probes based on genetics report
probes <- create_patient_d_probes()
gene_coords <- load_gene_coordinates("gene_order.txt")
probes <- map_genes_to_probes(gene_coords, probes)

# Score with non-cancer cells as reference
non_cancer <- setdiff(unique(seurat_bx3$Lineage), "Cancer")
scores <- score_probes(seurat_bx3, probes,
                       reference_group = non_cancer,
                       group_col = "Lineage")

# Validate probes
stats <- compute_probe_stats(scores, cancer_group = "Cancer")
# Validated: 11q13_gain, 8q_gain, 17q22_23_gain

# Classify using only validated probes
classification <- classify_cells(scores, method = "gmm",
                                  features = "validated", stats = stats)

# Evaluate against cell type annotations
eval_results <- compare_to_celltype(classification, seurat_bx3,
                                     cell_type_col = "Lineage",
                                     cancer_types = "Cancer")
print_evaluation(eval_results)
# Accuracy=66.6%, Specificity=78.5%, Cohen's d=2.6
```

## Multi-Patient Results (CosMx 960-gene panel)

| Patient | Timepoints | Cells | Validated Probes | Accuracy | Cohen's d |
|---------|-----------|-------|-----------------|----------|-----------|
| A | Bx2, Bx3, Bx4 | 123,139 | 11q13_gain, 1q_gain, 18p11_gain | 71.2% | 2.60 |
| B | Bx1, Bx4 | 56,719 | 3q_gain, 17q_gain, 8q_gain | 69.3% | 2.68 |
| C | Bx1, Bx2 | 57,017 | 17q_gain, 8q_gain, 1q_gain, 11q13_gain | 63.5% | 2.84 |
| D | Bx3 | 49,235 | 11q13_gain, 8q_gain, 17q22_23_gain | 66.6% | 2.60 |

## Multi-Timepoint Spatial Visualization

For patients with multiple biopsies, use `facet_col` to display each timepoint separately:

```r
# Spatial plots faceted by biopsy timepoint
plot_spatial_cnv(seurat_obj, classification = classification,
                 feature = "classification", facet_col = "Timepoint")
```

## Running the Analysis Scripts

Complete analysis scripts for all patients are in `inst/scripts/`:

```bash
# Run individual patient analyses
Rscript inst/scripts/run_patientD_validation.R   # Patient D (Bx3)
Rscript inst/scripts/run_patientA.R              # Patient A (Bx2, Bx3, Bx4)
Rscript inst/scripts/run_patientB.R              # Patient B (Bx1, Bx4)
Rscript inst/scripts/run_patientC.R              # Patient C (Bx1, Bx2)

# Regenerate all figures with large fonts for publication
Rscript inst/scripts/regenerate_plots_largefont.R

# Combined probe comparison across all patients
Rscript inst/scripts/combined_probe_comparison.R
```

**Required input files:**
- Seurat object: `SMMART_with_Lineage.rds` (345,207 cells, 960 RNA genes)
- Gene coordinates: `gene_order.txt` (tab-separated: gene, chr, start, end)

Each script produces all visualizations (spatial projections, heatmaps, genome-wide plots, classification summaries) and exports data in CSV/BED/SEG formats.

## Why spatialCNV Works

| Method | Genes Required | CosMx Compatible | Approach |
|--------|----------------|------------------|----------|
| InferCNV | >100 per window | No | Sliding window |
| CopyKat | >25 per window | No | Sliding window |
| **spatialCNV** | **3+ per probe** | **Yes** | **Prior knowledge** |

## Output Formats

- **CSV**: Cell x probe score matrix with metadata
- **BED**: Probe regions for genome browser
- **BedGraph**: Continuous signal track
- **SEG**: IGV-compatible segmentation
- **Seurat**: Updated object with CNV metadata

## Citation

If you use spatialCNV in your research, please cite:

> Mohammed H, et al. (2026). Expression-based CNV detection from sparse spatial
> transcriptomics panels using prior knowledge. *Nature Cell Biology* (in preparation).

## License

MIT License

## Contact

Hisham Mohammed - mohammeh@ohsu.edu

OHSU Knight Cancer Institute
