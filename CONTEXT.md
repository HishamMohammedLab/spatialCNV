# spatialCNV Package - Development Context

**Last Updated:** 2026-02-06
**Status:** Functional, validated on Patient D Bx3

---

## Quick Resume

To continue development:
```r
# Load package
devtools::load_all("~/Desktop/Spatial CosmX project/spatialCNV")

# Run on Patient D (example)
Rscript ~/Desktop/Spatial CosmX project/spatialCNV/inst/scripts/run_patientD_validation.R
```

---

## Package Location

```
/Users/mohammeh/Desktop/Spatial CosmX project/spatialCNV/
```

## Key Data Files

| File | Path |
|------|------|
| Seurat object | `~/Topic_UMAP_Publication/LR_Analysis/Epithelial_Analysis/SMMART_with_Lineage.rds` |
| Gene coordinates | `~/PatientD_Metacell_inferCNV/gene_order.txt` |
| Output directory | `~/Desktop/Spatial CosmX project/New Figures for paper/CNV_spatialCNV_Package/` |
| Previous results | `~/Desktop/Spatial CosmX project/New Figures for paper/CNV_Analysis_PatientD/` |

---

## Recent Changes (2026-02-06)

### 1. Spatial Plot Points
- **Changed:** `point_size=0.3`, `shape=20`, `stroke=0` (smaller filled circles, no border)
- **File:** `R/visualization.R` line ~347

### 2. Removed Gridlines
- All plots now have `panel.grid = element_blank()`
- Affected functions: `plot_spatial_cnv`, `plot_probe_comparison`, `plot_classification_summary`, `plot_genome_wide`, `plot_probe_browser`

### 3. Heatmap Improvements
- **No clustering** - cells ordered by classification (CNV_altered top, diploid bottom)
- **Random within groups** - cells shuffled randomly within each class
- **Removed chromosome bar** - only shows "CNV Type" annotation
- **GAIN/LOSS grouped** - GAIN probes on left, LOSS probes on right, with gap between
- **File:** `R/visualization.R` function `plot_cnv_heatmap()`

### 4. New Function: `print_probe_genes()`
- Prints all genes in each probe
- `print_probe_genes(probes)` - console output
- `print_probe_genes(probes, return_df = TRUE)` - returns data.frame
- **File:** `R/gene_mapping.R`

---

## Package Structure

```
spatialCNV/
├── R/
│   ├── probe_design.R      # create_guided_probes, create_pancancer_probes, create_tiling_probes
│   ├── gene_mapping.R      # map_genes_to_probes, load_gene_coordinates, print_probe_genes
│   ├── probe_scoring.R     # score_probes, compute_probe_stats, compute_log2fc
│   ├── classification.R    # classify_cells, evaluate_classification, compare_to_celltype
│   ├── visualization.R     # plot_cnv_heatmap, plot_spatial_cnv, plot_probe_comparison, etc.
│   ├── export.R            # export_cnv_data, export_seurat, export_classification
│   └── utils.R             # Helper functions
├── inst/
│   ├── scripts/
│   │   ├── run_patientD_validation.R    # Main validation script
│   │   └── benchmarking_comparison.R    # Comparison with InferCNV/CopyKat
│   └── manuscript/
│       └── methods_spatialCNV.md        # Methods write-up
├── NAMESPACE
├── DESCRIPTION
└── README.md
```

---

## Core Pipeline

```r
library(Seurat)
devtools::load_all("~/Desktop/Spatial CosmX project/spatialCNV")

# 1. Load data
seurat_obj <- readRDS("path/to/seurat.rds")
gene_coords <- load_gene_coordinates("path/to/gene_order.txt")

# 2. Create and map probes
probes <- create_patient_d_probes()  # or create_guided_probes(), create_pancancer_probes()
probes <- map_genes_to_probes(gene_coords, probes)

# 3. Score probes (reference_group = cell type labels, not cell IDs)
scores <- score_probes(
  seurat_obj,
  probes,
  reference_group = c("Fibroblast", "Endothelial", "Myeloid"),  # non-cancer types
  group_col = "Lineage"  # or "cell_type", etc.
)

# 4. Compute statistics and validate probes
stats <- compute_probe_stats(scores, cancer_group = "Cancer")

# 5. Classify cells (use validated probes for best results)
classification <- classify_cells(scores, method = "gmm", features = "validated", stats = stats)

# 6. Evaluate (if ground truth available)
eval_results <- compare_to_celltype(classification, seurat_obj,
                                     cell_type_col = "Lineage",
                                     cancer_types = "Cancer")
print_evaluation(eval_results)

# 7. Visualize
plot_cnv_heatmap(scores, classification, filename = "heatmap.pdf")
plot_spatial_cnv(seurat_obj, classification = classification, feature = "classification")
plot_probe_comparison(scores)

# 8. Export
export_cnv_data(scores, classification, output_dir = "results/")
```

---

## Key API Notes

| Function | Key Parameters | Notes |
|----------|----------------|-------|
| `map_genes_to_probes()` | `gene_coords, probes` | gene_coords FIRST, probes SECOND |
| `score_probes()` | `reference_group` | Cell type LABELS (e.g., "Fibroblast"), not cell IDs |
| `compute_probe_stats()` | `cancer_group` | String label (e.g., "Cancer"), not logical vector |
| `classify_cells()` | `features = "validated"` | Use validated probes for best performance |
| `plot_spatial_cnv()` | `feature` | Pass probe_id directly as feature (e.g., `feature = "11q13_gain"`) |

---

## Validated Probes (Patient D Bx3)

| Probe | Event | N Genes | Effect Size | Key Genes |
|-------|-------|---------|-------------|-----------|
| 11q13_gain | GAIN | 4 | 0.814 | CCND1, RELT, SERPINH1, WNT11 |
| 8q_gain | GAIN | 5 | 0.791 | MYC, NDRG1, PTK2, PSCA, LY6D |
| 17q22_23_gain | GAIN | 9 | 0.550 | MPO, RNF43, MRC2, ACE, SOX9, ... |

**Classification Performance:** Accuracy=66.6%, Specificity=78.5%, Cohen's d=2.60

---

## Running on New Samples

### Same Patient, Different Timepoint
```r
# Change subset criteria
seurat_bx1 <- subset(seurat_obj, Patient == "Patient_D" & Timepoint == "Bx1")

# Use same probes, re-run scoring
scores_bx1 <- score_probes(seurat_bx1, probes,
                            reference_group = non_cancer_types,
                            group_col = "Lineage")
```

### Different Patient
```r
# Check available patients/timepoints
table(seurat_obj$Patient, seurat_obj$Timepoint)

# Subset
seurat_A <- subset(seurat_obj, Patient == "Patient_A")

# May need different probes if genetics report differs
# Or use pan-cancer probes:
probes_pancancer <- create_pancancer_probes("breast")
probes_pancancer <- map_genes_to_probes(gene_coords, probes_pancancer)
```

---

## Seurat Object Metadata Columns

From `SMMART_with_Lineage.rds`:
- `Patient`: "Patient_A", "Patient_B", "Patient_C", "Patient_D"
- `Timepoint`: "Bx1", "Bx2", "Bx3", "Bx4"
- `Lineage`: "Cancer", "Fibroblast", "Myeloid", "Endothelial - Vascular", "Pericyte", "B Lymphocyte", "T Lymphocyte", "Adipocyte", "Endothelial - Lymphatic", "Plasma", "Epithelial"
- Spatial coords: `x_global_px`, `y_global_px`

---

## Known Issues / TODO

1. **LOSS probes show negative effect sizes** - Expression doesn't track CNV well for losses (biological, not bug)
2. **2q34_gain probe** - No genes mapped from CosMx panel (warning expected)
3. **mclust package** - Must use `library(mclust)` not just `requireNamespace()` for GMM

---

## Output Files Generated

From `CNV_spatialCNV_Package/`:
- `PatientD_Bx3_CNV_Heatmap.pdf` - Main heatmap (GAIN left, LOSS right)
- `PatientD_Bx3_Spatial_*.pdf` - Spatial projections
- `PatientD_Bx3_ProbeComparison.pdf` - Violin plots
- `PatientD_Bx3_ClassificationSummary.pdf` - Multi-panel summary
- `PatientD_Bx3_GenomeWide.pdf` - Chromosome-wide view
- `PatientD_Bx3_ProbeGenes.csv` - All genes per probe
- `PatientD_Bx3_scores.csv` - Full score matrix
- `PatientD_Bx3_probes.bed` - Genome browser format
- `PatientD_Bx3.seg` - IGV format

---

## Test Commands

```bash
# Load and check package
cd ~/Desktop/Spatial\ CosmX\ project/spatialCNV
R -e 'devtools::load_all("."); print(ls("package:spatialCNV"))'

# Run full validation
Rscript inst/scripts/run_patientD_validation.R

# Quick test
R -e 'devtools::load_all("."); probes <- create_patient_d_probes(); print(probes)'
```
