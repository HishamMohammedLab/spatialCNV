# FILE_MAP.md - spatialCNV Package Resources

## Overview

This document maps existing project files to the spatialCNV package architecture.

---

## Core Data Files

### Gene Coordinates
| File | Path | Module |
|------|------|--------|
| Gene order file | `/Users/mohammeh/PatientD_Metacell_inferCNV/gene_order.txt` | gene_mapping.R |
| Format: Tab-separated (Gene, Chr, Start, End) | 957 genes, hg38 coordinates | `load_gene_coordinates()` |

### Seurat Objects
| File | Path | Module |
|------|------|--------|
| Main Seurat | `/Users/mohammeh/Topic_UMAP_Publication/LR_Analysis/Epithelial_Analysis/SMMART_with_Lineage.rds` | probe_scoring.R |
| Size: 338 MB | Multi-patient (A, B, C, D), Lineage annotations | `score_probes()` |

### Spatial Polygon Files
| File | Path | Description |
|------|------|-------------|
| R1124_322091-polygons.csv | `/Users/mohammeh/Downloads/SMMART/` | Patient D Bx3 (~50k cells) |
| R1124_321955-polygons.csv | `/Users/mohammeh/Downloads/SMMART/` | Largest (~85k cells) |
| R1124_322118-polygons.csv | `/Users/mohammeh/Downloads/SMMART/` | ~50k cells |
| R1124_265607-polygons.csv | `/Users/mohammeh/Downloads/SMMART/` | ~7k cells |

---

## Existing CNV Analysis Scripts

### Module 1: Probe Design
| Script | Path | Functions to Extract |
|--------|------|---------------------|
| PatientD_Optimized_CNV_Probes.R | `/Users/mohammeh/Desktop/Spatial CosmX project/Code for TITAN PAPER/` | Probe definitions, gene-to-probe mapping |

### Module 2: Probe Scoring
| Script | Path | Functions to Extract |
|--------|------|---------------------|
| (Embedded in above) | - | Z-score calculation, reference normalization |

### Module 4: Visualization
| Script | Path | Functions to Extract |
|--------|------|---------------------|
| PatientD_Bx3_CNV_GenomeBrowser.R | `/Users/mohammeh/Desktop/Spatial CosmX project/Code for TITAN PAPER/` | BED/BedGraph/SEG export |
| PatientD_Bx3_SingleCell_CNV_Heatmap.R | `/Users/mohammeh/Desktop/Spatial CosmX project/Code for TITAN PAPER/` | Heatmap generation |
| PatientD_Bx3_CNV_SpatialProjection.R | `/Users/mohammeh/Desktop/Spatial CosmX project/Code for TITAN PAPER/` | Spatial centroid plots |
| PatientD_Bx3_CNV_SpatialPolygons.R | `/Users/mohammeh/Desktop/Spatial CosmX project/Code for TITAN PAPER/` | Spatial polygon plots |
| PatientD_Bx3_CNV_ChromPlot_WithProbes.R | `/Users/mohammeh/Desktop/Spatial CosmX project/Code for TITAN PAPER/` | Genome-wide plots |
| PatientD_AllBx_CNV_Heatmap_TopProbes.R | `/Users/mohammeh/Desktop/Spatial CosmX project/Code for TITAN PAPER/` | Multi-timepoint heatmaps |
| PatientD_AllBx_CNV_SpatialCentroids.R | `/Users/mohammeh/Desktop/Spatial CosmX project/Code for TITAN PAPER/` | Multi-timepoint spatial |

### Patient A Analysis
| Script | Path | Notes |
|--------|------|-------|
| PatientA_CNV_Probe_Analysis.R | `/Users/mohammeh/Desktop/Spatial CosmX project/Code for TITAN PAPER/` | Second patient validation |

---

## Existing Output Files (Validation Reference)

### Patient D CNV Analysis
Location: `/Users/mohammeh/Desktop/Spatial CosmX project/New Figures for paper/CNV_Analysis_PatientD/`

| File | Purpose |
|------|---------|
| PatientD_Bx3_CNV_GenomeOrdered.csv | Full genome CNV data |
| PatientD_Bx3_CNV_CellType_Stats.csv | Per-probe cancer vs non-cancer stats |
| PatientD_Bx3_CNV_Wilcoxon_Tests.csv | Statistical test results |
| PatientD_Bx3_CNV.bed | Genome browser BED format |
| PatientD_Bx3_CNV.bedGraph | Continuous signal track |
| PatientD_Bx3_CNV.seg | IGV segmentation format |
| CNV_Methods.md | Methods documentation |

### PDFs (Expected Outputs)
| File | Visualization Type |
|------|-------------------|
| PatientD_Bx3_CNV_GenomePlot.pdf | Genome-wide plot |
| PatientD_Bx3_CNV_ByChromosome.pdf | Per-chromosome breakdown |
| PatientD_Bx3_SingleCell_CNV_Heatmap.pdf | Cell x probe heatmap |
| PatientD_AllBx_CNV_Heatmap_TopProbes.pdf | Temporal heatmap |
| Spatial_Probes/*.pdf | Spatial projections |
| Spatial_Polygons/*.pdf | Polygon-based spatial |

---

## Documentation Files

| File | Path | Content |
|------|------|---------|
| CNV_Analysis_Context.md | `/Users/mohammeh/Desktop/Spatial CosmX project/Context files/` | Full methodology, probe definitions, results |
| spatialCNV_claude_code_prompts.md | `/Users/mohammeh/Desktop/Spatial CosmX project/` | Package build plan (5 phases) |
| SESSION_MEMORY_2026_01_24.md | `/Users/mohammeh/Desktop/Spatial CosmX project/` | Previous session context |

---

## Package inst/extdata Files

### Created in Phase 0
| File | Source |
|------|--------|
| hg38_cytoband.tsv | Downloaded from UCSC |
| breast_cancer_cnvs.csv | Literature compilation |
| example_genetics_report.csv | Patient D genetic events |

### To Create in Phase 1
| File | Source |
|------|--------|
| hg38_gene_coords.tsv | Derived from gene_order.txt (optional, can use gene_order.txt directly) |

---

## Patient D Probe Definitions (from CNV_Analysis_Context.md)

### GAIN Probes
| Probe ID | Chr | Coordinates | Key Genes |
|----------|-----|-------------|-----------|
| 11q13_gain | chr11 | 69-77 Mb | CCND1, RELT, SERPINH1, WNT11 |
| 8q_gain | chr8 | 127-145 Mb | MYC region |
| 17q22_23_gain | chr17 | 58-75 Mb | RNF43, PPM1D, BRIP1 |
| 1q_gain | chr1 | 142-250 Mb | 52 genes |
| 7q34_gain | chr7 | 140-145 Mb | BRAF |

### LOSS Probes
| Probe ID | Chr | Coordinates | Key Genes |
|----------|-----|-------------|-----------|
| 22q12_loss | chr22 | 28-32 Mb | CHEK2 |
| 16q_loss | chr16 | 46-90 Mb | CDH1 |
| 8p_loss | chr8 | 0-45 Mb | - |
| 17p13_loss | chr17 | 0-15 Mb | TP53 |
| 9p21_loss | chr9 | 20-25 Mb | CDKN2A |
| 11q24_loss | chr11 | 125-135 Mb | CHEK1 |
| 3p25_loss | chr3 | 0-15 Mb | FANCD2 |

---

## Technical Notes

1. **Y-axis flip**: Use `-y_global_px` for correct tissue orientation
2. **Seurat v5 syntax**: Use `GetAssayData(obj, assay = "RNA", layer = "data")`
3. **Polygon file prefix**: R1124_* = RNA, R1134_* = Protein
4. **Cell counts (Patient D)**:
   - Bx1: 18,548 cancer + 30,382 non-cancer
   - Bx2: 3,438 cancer + 6,729 non-cancer
   - Bx3: 20,743 cancer + 28,492 non-cancer

---

## Missing Files (to generate)

| File | Module | Notes |
|------|--------|-------|
| tests/testthat/*.R | All | Unit tests |
| vignettes/spatialCNV_tutorial.Rmd | - | Package vignette |
| inst/scripts/Patient_D_analysis.R | - | Reproducible example |

---

*Last updated: February 6, 2026*
