# Reproducibility Guide

## 1. Overview

This document describes the software environment, data organisation and analysis workflow used in the TCGA-COAD colorectal cancer transcriptomics project.

The repository contains processed gene-expression data, sample metadata, R and Python analysis scripts, result tables, visualisations and the final analysis report.

**Important:** The repository does not contain the original GDC STAR count files. Therefore, the repository supports reproduction of selected downstream analyses from the included processed data, but it is not a complete raw-data-to-results pipeline.

## 2. Data source

The dataset was obtained from The Cancer Genome Atlas (TCGA) through the National Cancer Institute's Genomic Data Commons (GDC).

- Project: TCGA-COAD
- Data category: Transcriptome Profiling
- Data type: Gene Expression Quantification
- Workflow: STAR - Counts
- Total samples: 48
- Primary tumour samples: 24
- Solid tissue normal samples: 24
- Matched patients: 24

The analysis uses matched tumour and normal samples from the same patients.

Data portal: https://portal.gdc.cancer.gov/

## 3. Software environment

The analysis was performed on an Apple Silicon Mac running macOS Sonoma.

| Software | Version |
|---|---|
| macOS | Sonoma 14.3.1 |
| R | 4.4.2 |
| Python | 3.11 |
| Bioconductor | 3.20 |
| Git | 2.39.3 |

### Main R packages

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

### Main Python packages

- pandas
- NumPy
- SciPy
- scikit-learn
- matplotlib
- seaborn

Python dependencies are listed in `requirements.txt`.

The R package environment is documented in `reports/session-info.txt`.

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

Records selected GDC file information used during data preparation.

## 5. Analysis workflow

The project combines R-based transcriptomic analysis with Python-based exploratory machine learning.

### R analysis

The R scripts perform downstream analysis using the processed expression data and analysis results included in the repository.

Relevant scripts include:

- `scripts/R/06_volcano_plot.R` — differential-expression visualisation.
- `scripts/R/07_pathway_enrichment.R` — Hallmark pathway enrichment analysis.
- `scripts/R/08_pca_analysis.R` — principal component analysis.
- `scripts/R/09_sample_heatmap.R` — sample-level expression heatmap.
- `scripts/R/11_export_ml_data_corrected.R` — preparation and export of the machine-learning expression matrix.

The repository also includes differential-expression result tables generated during the earlier DESeq2 analysis.

These downstream scripts should not be interpreted as a complete replacement for the original GDC download and sample-preparation workflow.

### Python analysis

The Python scripts perform exploratory classification and permutation testing.

- `scripts/python/10_machine_learning.py` — logistic regression with patient-grouped cross-validation.
- `scripts/python/11_permutation_test.py` — patient-level permutation testing.
- `scripts/python/12_summarize_results.py` — summary of analysis results.

## 6. Running the analyses

Run commands from the project root directory.

### R

Open an R session and set the project directory:

```r
setwd("~/Desktop/colorectal-cancer-transcriptomics")
```

Run the relevant downstream analysis scripts:

```r
source("scripts/R/06_volcano_plot.R")
source("scripts/R/07_pathway_enrichment.R")
source("scripts/R/08_pca_analysis.R")
source("scripts/R/09_sample_heatmap.R")
source("scripts/R/11_export_ml_data_corrected.R")
```

The required R packages must be installed.

### Python

Activate the virtual environment:

```bash
source .venv/bin/activate
```

Run the machine-learning analysis:

```bash
python scripts/python/10_machine_learning.py
```

Run the permutation test:

```bash
python scripts/python/11_permutation_test.py
```

Run the results summary:

```bash
python scripts/python/12_summarize_results.py
```

The scripts require the processed data files and dependencies described above.

## 7. Reproducibility considerations and limitations

- Differential-expression analysis used a paired design accounting for patient identity.
- Machine-learning cross-validation grouped samples by patient to prevent samples from the same patient appearing in both training and testing folds.
- Feature selection, imputation, scaling and model fitting were performed within the training-fold pipeline.
- Variance-stabilising transformation was calculated once across all 48 samples before cross-validation, without using condition labels. Consequently, preprocessing was not entirely independent across folds.
- The machine-learning analysis uses a relatively small cohort of 24 matched patients.
- Each cross-validation test fold contained only four or five samples.
- No independent external validation cohort was used.
- The machine-learning results are exploratory and do not establish clinical diagnostic performance.

## 8. Expected outputs

Analysis outputs are organised into:

- `results/differential_expression/`
- `results/enrichment/`
- `results/quality_control/`
- `results/machine_learning/`
- `figures/`

The detailed scientific methods, results and interpretation are available in:

`reports/TCGA_COAD_final_report.md`

## 9. Data availability

The original TCGA data can be accessed through the NCI Genomic Data Commons:

https://portal.gdc.cancer.gov/

The processed data and derived results included in this repository are provided for transparency and educational reproducibility.

## 10. Author

Keith Menezes

GitHub: https://github.com/Keith260117