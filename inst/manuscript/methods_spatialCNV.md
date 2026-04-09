# spatialCNV: Expression-Based CNV Detection for Sparse Spatial Transcriptomics Panels

## Methods

### Motivation

Conventional expression-based CNV inference tools such as InferCNV, CopyKat, and SCEVAN were developed for whole-transcriptome single-cell RNA sequencing data and require hundreds to thousands of genes per chromosome arm for reliable copy number estimation. These approaches fundamentally fail on targeted spatial transcriptomics platforms (CosMx SMI, MERFISH, Xenium) that profile only 500-1,000 genes, as the sparse gene coverage provides insufficient statistical power for genome-wide sliding window approaches. spatialCNV addresses this limitation by leveraging prior knowledge from patient genetics reports and/or recurrent cancer CNV databases to define targeted probe regions, enabling robust CNV detection from sparse spatial panels.

### Probe Design

spatialCNV supports three complementary probe design strategies:

**Mode A: Guided Probes.** When patient-specific genetics data is available (e.g., from clinical sequencing or WGS), users provide a table of copy number events with columns: gene symbol, chromosome, and event type (GAIN or LOSS). For each event, spatialCNV expands the genomic region to encompass the full cytoband containing the focal gene, with optional user-specified flanking extension (default: 5 Mb). Overlapping probes on the same chromosome with identical event types are merged to prevent redundant scoring.

**Mode B: Pan-Cancer Probes.** When patient genetics are unavailable, spatialCNV provides built-in probe sets for common cancer types. For breast cancer, this includes eight well-established recurrent CNV regions: 1q gain, 8q gain (MYC), 11q13 gain (CCND1), 17q12 gain (ERBB2), 20q13 gain, 8p loss, 16q loss (CDH1), and 17p loss (TP53). These regions were curated from TCGA and published breast cancer genomics studies.

**Mode C: Tiling Probes.** For discovery applications or genome-wide context visualization, spatialCNV can tile the genome into fixed-size bins (default: 50 Mb) and retain only bins containing a minimum number of panel genes (default: 3). Tiling probes are assigned an "UNKNOWN" event type, with directionality determined post-hoc from the observed expression patterns.

### Gene Mapping

Panel genes are assigned to probe regions based on genomic coordinate overlap. For each probe, spatialCNV identifies all genes whose coordinates intersect the probe boundaries. Users can specify overlap criteria: "any" (any overlap), "within" (gene fully contained), or "midpoint" (gene midpoint within probe). Probes with fewer than three mapped genes are flagged as potentially unreliable but retained for completeness.

### Probe Scoring Algorithm

For each cell $i$ and probe $p$, spatialCNV computes a z-score normalized probe score:

$$z_{ip} = \frac{\bar{x}_{ip} - \mu_p^{ref}}{\sigma_p^{ref}}$$

where $\bar{x}_{ip}$ is the mean log-normalized expression of probe $p$ genes in cell $i$, and $\mu_p^{ref}$ and $\sigma_p^{ref}$ are the mean and standard deviation computed across cells in the diploid reference population (typically non-cancer cells such as fibroblasts, endothelial cells, and immune cells).

For LOSS probes, z-scores are inverted (multiplied by -1) so that positive values consistently indicate CNV-consistent expression patterns regardless of event type. A minimum standard deviation floor (default: 0.01) prevents division by near-zero values in highly uniform probes.

**Optional Distance Weighting.** When focal genes are specified, spatialCNV can apply distance-based weights where genes closer to the focal event receive higher weight (linear decay from 1.0 at the focal gene to 0.5 at probe boundaries).

### Probe Validation

To identify probes with statistically significant separation between cancer and reference cells, spatialCNV computes per-probe statistics including:

- Mean z-score in cancer versus reference cells
- Effect size (difference in means)
- Wilcoxon rank-sum test p-value with Bonferroni correction

Probes are flagged as "validated" if they meet three criteria: (1) Bonferroni-corrected p < 0.05, (2) effect size > 0.3, and (3) direction consistent with expected CNV type (positive for both GAIN and inverted LOSS probes).

### CNV Burden Score

A per-cell composite CNV burden score is computed by summing z-scores across validated probes:

$$B_i = \sum_{p \in V} z_{ip}$$

where $V$ is the set of validated probes. Alternative aggregation methods (mean, maximum) are available.

### Cell Classification

spatialCNV classifies cells as CNV-altered versus diploid using Gaussian Mixture Models (GMM):

1. Fit a two-component GMM to the CNV burden scores using the mclust package with variable variance model ("V")
2. Assign the component with higher mean burden as "CNV-altered" and lower mean as "diploid"
3. Extract posterior probabilities as classification confidence scores

Alternative classification methods include:
- **K-means clustering** with confidence based on distance to cluster centers
- **Threshold-based** classification at a user-specified or median cutoff
- **Supervised** logistic regression when training labels are available

### Spatial Refinement (Optional)

To leverage spatial context, spatialCNV can apply k-nearest neighbor smoothing: for each cell, the proportion of spatially adjacent cells (k=10 neighbors in Euclidean coordinate space) with a different classification is computed. Cells where >70% of neighbors disagree have their confidence scores reduced by a user-specified penalty (default: 0.5).

### Classification Evaluation

spatialCNV computes both unsupervised and supervised quality metrics:

**Unsupervised metrics:**
- Separation (Cohen's d): difference in mean CNV burden between classes divided by pooled standard deviation
- Bimodality coefficient: indicator of distribution bimodality
- Mean classification confidence

**Supervised metrics (when ground truth available):**
- Confusion matrix
- Accuracy, sensitivity, specificity
- Precision, F1 score, balanced accuracy

### Export Formats

Results are exported in standard formats for downstream analysis:
- **CSV**: Full cell × probe score matrix with metadata
- **BED**: Probe regions for genome browser visualization
- **BedGraph**: Per-probe mean z-score as continuous signal track
- **SEG**: IGV-compatible segmentation format
- **Summary CSV**: Per-probe statistics table

### Software Implementation

spatialCNV is implemented as an R package compatible with Seurat v5+ objects. Dependencies include: Seurat (>= 5.0), dplyr, ggplot2, pheatmap, patchwork, mclust, and data.table. The package is available at [repository URL] under MIT license.

### Application to Four Breast Cancer Patients

spatialCNV was applied to CosMx SMI data from four metastatic breast cancer patients (Patients A-D), each with multiple serial biopsy timepoints profiled on a 960-gene panel. All non-cancer cell types (as determined by Lineage annotations) served as the diploid reference population. Probes were designed using guided mode from each patient's clinical genetics report.

**Patient D (Bx3; 49,235 cells).** 15 probes were designed (6 GAIN, 9 LOSS) based on comprehensive WGS data. Three gain probes validated: 11q13_gain (CCND1 region; d = 0.81, 4 genes), 8q_gain (MYC region; d = 0.79, 37 genes), and 17q22_23_gain (ERBB2/CDK12 region; d = 0.55, 26 genes). Classification performance: accuracy = 66.6%, specificity = 78.5%, Cohen's d = 2.60.

**Patient A (Bx2, Bx3, Bx4; 123,139 cells).** 7 probes (3 GAIN, 4 LOSS). Three gain probes validated: 11q13_gain (d = 1.35), 1q_gain (MDM4/DDR2 region; d = 1.01), and 18p11_gain (YES1/TYMS; d = 0.32). Classification: accuracy = 71.2%, specificity = 77.8%, sensitivity = 58.8%, Cohen's d = 2.60. Multi-timepoint spatial visualization used faceted panels per biopsy.

**Patient B (Bx1, Bx4; 56,719 cells).** 5 probes (3 GAIN, 2 LOSS). Three gain probes validated: 3q_gain (PIK3CB/ATR; d = 0.93), 17q_gain (PRKAR1A/PRKCA; d = 0.83), and 8q_gain (MYC; d = 0.63). Classification: accuracy = 69.3%, specificity = 73.4%, sensitivity = 62.2%, Cohen's d = 2.68.

**Patient C (Bx1, Bx2; 57,017 cells).** The genetics report for Patient C documented only losses. To screen for unreported gains, gain probes validated in other patients were included (11q13_gain, 1q_gain, 8q_gain, 3q_gain, 17q_gain), alongside 4 reported loss probes (9p21_loss, 9q34_loss, 13q_loss, 6q25_loss). Four gain probes validated: 17q_gain (d = 0.44), 8q_gain (d = 0.40), 1q_gain (d = 0.32), and 11q13_gain (d = 0.31). None of the reported loss probes reached the validation threshold (effect size > 0.3), consistent with the expected lower sensitivity of expression-based methods for detecting copy number losses in sparse panels. Classification: accuracy = 63.5%, specificity = 74.2%, sensitivity = 44.1%, Cohen's d = 2.84.

Across all four patients, gain events were consistently more detectable than losses, with validated gain probes achieving effect sizes of 0.31-1.35. All patients showed strong class separation (Cohen's d > 2.5). Recurrent validated events across patients included 11q13_gain (Patients A, C, D), 8q_gain (Patients B, C, D), 1q_gain (Patients A, C), and 17q_gain (Patients B, C).

---

## Supplementary Methods

### Cytoband Coordinates

Cytoband coordinates were obtained from the UCSC Genome Browser hg38 assembly (http://hgdownload.cse.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz). Chromosome sizes follow the GRCh38/hg38 reference genome.

### Breast Cancer Recurrent CNV Regions

The built-in breast cancer probe set includes the following recurrent CNV regions based on TCGA and published studies:

| Region | Cytoband | Event | Key Genes | Frequency |
|--------|----------|-------|-----------|-----------|
| 1q gain | 1q21-44 | GAIN | S100A8, S100A9, MDM4 | ~50% |
| 8q gain | 8q24 | GAIN | MYC | ~40% |
| 11q13 amp | 11q13 | GAIN | CCND1, RSF1, PAK1 | ~15% |
| 17q12 amp | 17q12 | GAIN | ERBB2 | ~20% |
| 20q13 gain | 20q13 | GAIN | ZNF217, AURKA | ~25% |
| 8p loss | 8p21-23 | LOSS | - | ~35% |
| 16q loss | 16q22-24 | LOSS | CDH1 | ~40% |
| 17p loss | 17p13 | LOSS | TP53 | ~30% |

### Cross-Patient Probe Screening

When a patient's genetics report is incomplete (e.g., documenting only one event type), spatialCNV enables screening of probe regions validated in other patients from the same cohort. This approach identified four unreported gain events in Patient C, demonstrating that the probe scoring framework can detect CNV events without prior genetic knowledge when the affected genomic region contains sufficient panel genes. The cross-patient screening approach effectively combines the specificity of guided probes with the discovery potential of pan-cancer probes.

### Gains vs Losses Sensitivity

Across all four patients, copy number gains were consistently more detectable than losses by spatialCNV. This asymmetry is expected: gains increase expression of genes within amplified regions, producing a stronger signal relative to the diploid baseline, whereas losses reduce expression from an already-low baseline in sparse spatial panels where many genes have near-zero expression. Homozygous deletions (CN=0) are theoretically detectable but affect fewer genes in sparse panels.

### Comparison with Existing Methods

InferCNV and CopyKat both rely on genome-wide expression smoothing across chromosomal windows, typically using 50-200 genes per window. With a 960-gene spatial panel distributed across 22 autosomes (~44 genes per chromosome on average), these methods cannot construct reliable windows and produce predominantly noise. spatialCNV circumvents this limitation by (1) focusing on pre-defined regions of expected CNV activity, (2) aggregating all available genes per region rather than requiring contiguous windows, and (3) using robust z-score normalization rather than rolling averages.
