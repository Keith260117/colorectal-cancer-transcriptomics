# Reproducibility Guide

## 1. Overview

This document describes the software environment, data organisation and analysis workflow used in the TCGA-COAD colorectal cancer transcriptomics project.

The repository contains processed gene-expression data, sample metadata, R and Python analysis scripts, result tables, visualisations and the final analysis report.

The original GDC source files are not included in this repository.

## 2. Data source

The dataset was obtained from The Cancer Genome Atlas (TCGA) through the NCI Genomic Data Commons.

- Project: TCGA-COAD
- Data category: Transcriptome Profiling
- Data type: Gene Expression Quantification
- Workflow: STAR - Counts
- Samples: 48
- Matched patients: 24

The analysis uses 24 primary tumour samples and 24 matched solid tissue normal samples.

## 3. Software environment

The analysis was performed on an Apple Silicon Mac running macOS Sonoma.

| Software | Version |
|---|---|
| R | 4.4.2 |
| Python | 3.11 |
| Bioconductor | 3.20 |
| Salmon | 2.8.0 |
| Git | 2.39.3 |

### R packages

The main R packages used include:

- TCGAbiolinks
- DESeq2
- tximport
- fgsea
- msigdbr
- ggplot2
- dplyr
- tidyr
- pheatmap
- AnnotationDbi
- org.Hs.eg.db

### Python packages

The main Python packages include:

- pandas
- NumPy
- SciPy
- scikit-learn
- matplotlib
- seaborn

Python dependencies are listed in `requirements.txt`.

## 4. Repository data files

### Processed expression data

`data/processed/TCGA_COAD_raw_count_matrix.rds`

Contains the raw gene-count matrix used for differential-expression analysis.

`data/processed/TCGA_COAD_ML_expression_corrected.csv`

Contains the variance-stabilised expression matrix used in the exploratory machine-learning workflow.

### Metadata

`data/metadata/TCGA_COAD_sample_metadata.csv`

Contains sample identifiers, patient identifiers and sample conditions.

`data/metadata/TCGA_COAD_candidate_files.csv`

Records the selected GDC file information used during data preparation.

## 5. Analysis workflow

The scripts are organised into R and Python components.

### R analysis

Run the following scripts from the project root directory in R.

**Differential expression and visualisation**

1. `scripts/R/06_volcano_plot.R`
2. `scripts/R/07_pathway_enrichment.R`
3. `scripts/R/08_pca_analysis.R`
4. `scripts/R/09_sample_heatmap.R`

**Machine-learning data preparation**

5. `scripts/R/11_export_ml_data_corrected.R`

The corrected expression matrix is already included in the repository. This script is provided to document the transformation and export process.

### Python analysis

Activate the Python virtual environment and run the following commands from the project root:

```bash
source .venv/bin/activate

python scripts/python/10_machine_learning.py

python scripts/python/11_permutation_test.py

python scripts/python/12_summarize_results.py
```

The machine-learning script performs patient-grouped cross-validation. The permutation script evaluates the observed ROC-AUC against patient-level label permutations. The summary script collects key analysis results.

## 6. Running R scripts

From the project root in an R session:

```r
setwd("~/Desktop/colorectal-cancer-transcriptomics")

source("scripts/R/06_volcano_plot.R")
source("scripts/R/07_pathway_enrichment.R")
source("scripts/R/08_pca_analysis.R")
source("scripts/R/09_sample_heatmap.R")
```

The scripts require the relevant R packages to be installed.

## 7. Reproducibility considerations

- The differential-expression analysis uses a paired design to account for patient identity.
- The machine-learning cross-validation groups samples by patient to prevent samples from the same patient appearing in both training and test folds.
- Feature selection, imputation, scaling and model fitting are performed within the training-fold pipeline.
- Variance-stabilising transformation was calculated once across all 48 samples before cross-validation, without using condition labels. This means the preprocessing was not entirely independent across folds.
- The machine-learning analysis uses a relatively small cohort and should be interpreted as exploratory.
- No independent external validation cohort was used.

## 8. Expected outputs

Analysis outputs are organised into:

- `results/differential_expression/`
- `results/enrichment/`
- `results/quality_control/`
- `results/machine_learning/`
- `figures/`

The detailed scientific methods, results and interpretation are available in `reports/TCGA_COAD_final_report.md`.

## 9. Data availability

The original TCGA data can be accessed through the [NCI Genomic Data Commons Data Portal](https://portal.gdc.cancer.gov/).

The processed data and derived results included in this repository are provided for transparency and educational reproducibility.

## 10. Author

Keith Menezes

GitHub: https://github.com/Keith260117