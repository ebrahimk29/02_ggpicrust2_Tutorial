# ggpicrust2 — Functional Pathway Prediction and Differential Enrichment Analysis

**Tool**: ggpicrust2 — Yang et al., Bioinformatics 2023
**Official repository**: https://github.com/cafferychen777/ggpicrust2

This pipeline is a modified implementation of ggpicrust2. The original package API is used unchanged; modifications here cover multi-folder batch processing, fallback differential abundance testing (Kruskal–Wallis when LinDA fails), and a stricter feature-filtering step for KO tables.

---

## Table of Contents

1. [Background](#1-background)
2. [Requirements](#2-requirements)
3. [Data Preparation](#3-data-preparation)
4. [Configuration](#4-configuration)
5. [How the Pipeline Works](#5-how-the-pipeline-works)
6. [Statistical Methods](#6-statistical-methods)
7. [Output Structure](#7-output-structure)
8. [Figures and Interpretation](#8-figures-and-interpretation)
9. [Troubleshooting](#9-troubleshooting)
10. [Citation](#10-citation)

---

## 1. Background

PICRUSt2 (Phylogenetic Investigation of Communities by Reconstruction of Unobserved States) predicts the metagenome functional content of a microbial community from 16S rRNA amplicon data using ancestral state reconstruction. The output is a table of predicted gene family abundances — typically KEGG Orthology (KO) terms or MetaCyc pathway abundances — for each sample.

ggpicrust2 provides a complete workflow for analysing these predicted functional profiles:

- Normalisation and quality filtering of KO/pathway tables
- Alpha and beta diversity of functional profiles
- Differential abundance analysis using LinDA (Linear models for Differential Abundance)
- Publication-quality visualisation

### Scope of This Pipeline

This tutorial analyses two functional levels:

| Table | Content |
|-------|---------|
| KO (`ko_descript.tsv`) | Individual KEGG Orthology gene families with descriptions |
| Pathways (`pathways_descript.tsv`) | MetaCyc pathway abundances with descriptions |

Both tables are processed identically except for prevalence filter thresholds (25% for KO, 15% for pathways) and a KO-specific filter that removes hypothetical, uncharacterised, and transposase annotations.

---

## 2. Requirements

### Software

| Package | Version | Source |
|---------|---------|--------|
| R | ≥ 4.3.0 | CRAN |
| ggpicrust2 | latest | CRAN |
| tidyverse | any | CRAN |
| ggpubr | any | CRAN |
| ggrepel | any | CRAN |
| vegan | any | CRAN |
| patchwork | any | CRAN |
| RColorBrewer | any | CRAN |
| ggExtra | any | CRAN |
| MicrobiomeStat | any | CRAN |
| ComplexHeatmap | any | Bioconductor |

### Installation

```r
install.packages(c(
  "tidyverse", "ggpubr", "ggrepel", "vegan",
  "patchwork", "RColorBrewer", "ggExtra",
  "MicrobiomeStat", "ggpicrust2"
))

# ComplexHeatmap from Bioconductor
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("ComplexHeatmap")
```

---

## 3. Data Preparation

### 3.1 Input Files

Three files are required, placed in the working directory:

| File | Description |
|------|-------------|
| `meta.csv` | Sample metadata |
| `ko_descript.tsv` | KO abundance table with feature descriptions |
| `pathways_descript.tsv` | Pathway abundance table with feature descriptions |

These files are the standard output of PICRUSt2. The KO and pathway tables should include a feature-ID column (column 1), a description column (column 2), and one abundance column per sample.

### 3.2 Metadata File

```
sample_name,Groups
FN001,Control
FN002,Disease
FN003,Control
```

- Column 1 must be named `sample_name` (or the script renames it automatically)
- Column `Groups` must be a categorical variable with at least two levels
- Sample names must match the column headers in the KO/pathway tables

### 3.3 KO Table Format

```
function	description	FN001	FN002	FN003
K00001	alcohol dehydrogenase	123	456	234
K00002	alcohol dehydrogenase (NADP+)	78	210	90
```

The description column is used to produce human-readable labels in all figures. The script cleans these descriptions by removing KEGG identifiers, bracketed text, and truncating to reasonable length.

---

## 4. Configuration

At the top of `ggpicrust2_analysis.R`, set two variables:

```r
base_dir       <- "C:/path/to/your/data"  # directory containing meta.csv and .tsv files
target_folders <- c("your_folder")         # subfolder name(s) within base_dir to process
```

All outputs are written to `GGPICRUST2_PRO_RESULTS/` inside each processed folder.

---

## 5. How the Pipeline Works

For each dataset (KO and Pathways), the script runs four sequential analyses:

### Step 1 — Data Loading and Filtering

```
raw table → extract feature map (ID + description)
         → remove duplicated features
         → KO-specific: remove uncharacterised/hypothetical genes
         → convert abundance to numeric matrix
         → align samples with metadata
         → remove samples with zero total abundance
         → prevalence filter (remove features present in < 25% / 15% of samples)
         → remove zero-variance features
         → limit to top 1500 most variable features (prevents memory overflow in LinDA)
```

### Step 2 — Alpha Diversity

Shannon index is computed on the transposed, filtered abundance matrix using `vegan::diversity()`. A Kruskal–Wallis test is performed across groups, and the p-value is reported in the plot subtitle. Individual samples are plotted as jittered points over a violin + box plot.

### Step 3 — PCA Ordination

PCA is run on the log1p-transformed, transposed abundance matrix (`prcomp`, `scale. = TRUE`). The first two principal components are plotted with group-coloured points. 95% confidence ellipses are drawn for groups with ≥ 4 samples. Marginal density plots are added using `ggExtra::ggMarginal()`.

### Step 4 — Differential Abundance Analysis

LinDA (from the `MicrobiomeStat` package) is the primary method:

```r
linda(abund_filt, meta_filt, formula = "~Groups", alpha = 0.05)
```

If LinDA fails (e.g., due to rank deficiency or insufficient samples), the script falls back to Kruskal–Wallis tests per feature with BH correction. The fallback log-fold change is computed as the signed difference between the maximum and minimum group means on the log1p scale.

Results are written to `KO_DAA_Results.csv` and `Pathways_DAA_Results.csv`.

### Step 5 — Volcano Plot

Features are classified as UP, DOWN, or NS based on `p_adjust < 0.05` and `|log2FoldChange| > 0.5`. The top 10 significant features are labelled using `ggrepel`. Labels use cleaned descriptions, not raw KO identifiers.

### Step 6 — Heatmap

The top 30 significant features by adjusted p-value are selected (or top 30 by variance if fewer than 5 are significant). Values are row-scaled (Z-score of log1p abundances). Columns are split and clustered by group. Feature labels use cleaned descriptions wrapped at 50 characters.

---

## 6. Statistical Methods

### Normalization

No explicit normalization is applied before LinDA; LinDA uses log-ratio transformations internally and is designed for compositional data.

For PCA and the heatmap, `log1p(x)` is applied to reduce the influence of high-abundance features.

### Differential Abundance — LinDA

LinDA fits a linear model on log-ratio transformed data using the Winsorisation-based compositional approach. It is robust to the compositionality of microbiome data and avoids the zero-inflation problems of naive log transforms.

Reference: Zhou H, et al. (2022). LinDA: Linear models for differential abundance analysis of microbiome compositional data. Genome Biology, 23, 95.

### Differential Abundance — Kruskal–Wallis (fallback)

A non-parametric rank-based test. Applied per feature; p-values corrected using BH. Used only when LinDA fails.

### Multiple Testing Correction

All p-values are corrected using the Benjamini–Hochberg (BH) method. The significance threshold for volcano plots and heatmap selection is `p_adjust < 0.05`.

---

## 7. Output Structure

```
GGPICRUST2_PRO_RESULTS/
├── KO_Alpha_Nature.png          ← Shannon alpha diversity — KO profiles
├── KO_PCA_Premium.png           ← PCA ordination — KO profiles
├── KO_Volcano_Nature.png        ← Differential abundance volcano — KO
├── KO_Heatmap_Premium.png       ← Heatmap of top 30 KO features
├── KO_DAA_Results.csv           ← Full LinDA / KW results for KO
├── Pathways_Alpha_Nature.png    ← Shannon alpha diversity — Pathways
├── Pathways_PCA_Premium.png     ← PCA ordination — Pathways
├── Pathways_Volcano_Nature.png  ← Differential abundance volcano — Pathways
├── Pathways_Heatmap_Premium.png ← Heatmap of top 30 pathway features
└── Pathways_DAA_Results.csv     ← Full LinDA / KW results for Pathways
```

### DAA Results Table Columns

| Column | Description |
|--------|-------------|
| `feature` | KO ID or pathway ID |
| `log2FoldChange` | Estimated effect size |
| `stat` | LinDA test statistic |
| `pvalue` | Raw p-value |
| `p_adjust` | BH-corrected p-value |
| `padj` | Alias for p_adjust (LinDA output) |

---

## 8. Figures and Interpretation

### Alpha Diversity — Shannon Index

![KO Alpha Diversity](figures/KO_Alpha_Nature.png)

Shannon index measures the functional diversity of the predicted metagenome. A higher Shannon index indicates a more evenly distributed functional repertoire. The Kruskal–Wallis p-value in the subtitle tests for significant differences across groups. Statistical significance here does not imply which specific functions differ — that is addressed by the differential abundance analysis.

---

![Pathways Alpha Diversity](figures/Pathways_Alpha_Nature.png)

---

### PCA Ordination

![KO PCA](figures/KO_PCA_Premium.png)

Each point is one sample. Samples clustering together have similar predicted functional profiles. Well-separated clusters indicate consistent functional differences between groups. Overlapping 95% ellipses suggest the functional profiles are similar across groups, and any detected differential features reflect smaller within-group-consistent differences.

---

![Pathways PCA](figures/Pathways_PCA_Premium.png)

---

### Volcano Plot

![KO Volcano](figures/KO_Volcano_Nature.png)

The x-axis is the log2 fold change (positive = higher in one group). The y-axis is –log10 of the adjusted p-value (higher = more significant). Points above the dashed line (p_adjust < 0.01) are highlighted. Red points are significantly enriched; blue are significantly depleted. Labelled features are the 10 most significant.

---

![Pathways Volcano](figures/Pathways_Volcano_Nature.png)

---

### Heatmap

![KO Heatmap](figures/KO_Heatmap_Premium.png)

Rows are the top 30 differential features; columns are samples grouped by condition. Values are Z-scores (row-scaled log1p abundances). Red indicates higher relative abundance than the row mean; blue indicates lower. Column clustering within each group reveals within-group sample variability.

---

![Pathways Heatmap](figures/Pathways_Heatmap_Premium.png)

---

## 9. Troubleshooting

**"Sample Mismatch! Common: N"**
The sample names in `meta.csv` (column `sample_name`) do not match the column headers in the KO/pathway table. Check for leading/trailing spaces or different delimiters (tab vs. comma).

**LinDA fails with memory error**
The default limit is 1500 features. If this still causes issues, reduce `max_feats` to 500–800 inside the script.

**"Skipping: too few features after filtering"**
Your prevalence filter (`min_prev`) may be too strict for a small dataset. For fewer than 20 samples, consider lowering to 0.10 (10%).

**Labels are raw KO IDs instead of descriptions**
The `ko_descript.tsv` file must include a description column as column 2. If your PICRUSt2 output lacks this, re-run PICRUSt2 with `--in_trait EC` or add descriptions using the KEGG REST API.

---

## 10. Citation

```bibtex
@article{yang2023ggpicrust2,
  title   = {ggpicrust2: an {R} package for {PICRUSt2} predicted functional
             profile analysis and visualization},
  author  = {Yang, Chen and others},
  journal = {Bioinformatics},
  volume  = {39},
  number  = {8},
  pages   = {btad470},
  year    = {2023},
  doi     = {10.1093/bioinformatics/btad470}
}

@article{douglas2020picrust2,
  title   = {{PICRUSt2} for prediction of metagenome functions},
  author  = {Douglas, Gavin M and others},
  journal = {Nature Biotechnology},
  volume  = {38},
  pages   = {685--688},
  year    = {2020},
  doi     = {10.1038/s41587-020-0548-6}
}

@article{zhou2022linda,
  title   = {{LinDA}: linear models for differential abundance analysis
             of microbiome compositional data},
  author  = {Zhou, Huijuan and others},
  journal = {Genome Biology},
  volume  = {23},
  pages   = {95},
  year    = {2022},
  doi     = {10.1186/s13059-022-02655-5}
}
```

Official ggpicrust2 repository (source of the core implementation used here):
https://github.com/cafferychen777/ggpicrust2
