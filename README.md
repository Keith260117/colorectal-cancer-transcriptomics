# Transcriptomic Analysis of Colorectal Cancer

**An RNA-sequencing analysis project using R, Python and publicly available TCGA data.**

This project investigates gene-expression differences between colorectal tumour tissue and matched normal tissue using RNA-sequencing data from The Cancer Genome Atlas (TCGA-COAD).

The workflow integrates paired differential gene-expression analysis, pathway enrichment, exploratory visualisation and machine learning. It demonstrates the application of statistical and computational methods to a cancer transcriptomics dataset.

## Research question

**Can gene-expression profiles distinguish colorectal tumour tissue from matched normal colorectal tissue?**

The project has four main objectives:

1. Identify genes that are differentially expressed between tumour and normal tissue.
2. Investigate biological pathways associated with the observed expression differences.
3. Visualise sample-level expression patterns and differential-expression results.
4. Explore whether gene-expression profiles can distinguish tumour from normal samples using a machine-learning approach.

## Dataset

| Characteristic | Description |
|---|---|
| Data source | The Cancer Genome Atlas (TCGA) |
| Project | TCGA-COAD |
| Cancer type | Colon adenocarcinoma |
| Data type | RNA-sequencing gene-expression counts |
| Total samples | 48 |
| Primary tumour samples | 24 |
| Solid tissue normal samples | 24 |
| Matched patients | 24 |

The analysis uses 24 matched tumour-normal pairs. Pairing the samples allows the differential-expression model to account for patient identity and reduce variation between individuals.

Data were obtained from the [NCI Genomic Data Commons (GDC)](https://portal.gdc.cancer.gov/) using the R package `TCGAbiolinks`.

The repository includes the processed count matrix, sample metadata and derived analysis outputs. The original GDC download files are not included.

## Analysis workflow

### 1. Data processing and quality control

- Retrieved TCGA-COAD gene-expression data through the GDC.
- Imported STAR gene-count files.
- Constructed a gene-by-sample count matrix.
- Prepared sample metadata and patient identifiers.
- Selected 24 matched tumour-normal patient pairs for downstream analysis.

### 2. Differential gene-expression analysis

Differential expression was analysed using **DESeq2** in R.

A paired design was used:

`~ patient_id + condition`

This model accounts for patient identity when comparing tumour and normal tissue.

The analysis included low-count filtering, statistical testing, multiple-testing adjustment and gene-symbol annotation.

### 3. Pathway enrichment analysis

Gene Set Enrichment Analysis (GSEA) was performed using:

- `fgsea`
- MSigDB Hallmark gene sets
- Ranked gene-level differential-expression statistics

This analysis was used to investigate broader biological processes associated with colorectal tumour tissue.

### 4. Exploratory visualisation

The project includes:

- Principal Component Analysis (PCA)
- Sample-level expression heatmap
- Differential-expression volcano plot
- Hallmark pathway enrichment plot

### 5. Exploratory machine learning

A logistic-regression classification pipeline was developed using Python and scikit-learn.

The pipeline included:

- Patient-grouped, stratified five-fold cross-validation.
- Median imputation and removal of zero-variance features.
- Feature selection within the training-fold pipeline.
- Feature scaling and logistic-regression classification.
- Evaluation using accuracy, precision, recall, F1-score and ROC-AUC.
- A patient-level permutation test using 1,000 permutations.

Samples from the same patient were kept within the same cross-validation fold to reduce the risk of patient-level information leakage between training and testing sets.

The variance-stabilising transformation was calculated once using all 48 samples, without using condition labels. Therefore, although feature selection and subsequent model preprocessing were fitted within each training fold, the entire workflow was not fully independent across folds. This limitation is considered when interpreting the results.

## Key findings

### Differential gene expression

The paired DESeq2 analysis retained **39,814 genes** after low-count filtering.

| Result | Number of genes |
|---|---:|
| Adjusted p-value below 0.05 | 15,574 |
| Adjusted p-value below 0.05 and absolute log2 fold change ≥ 1 | 8,063 |
| Upregulated in tumour tissue | 3,010 |
| Downregulated in tumour tissue | 5,053 |

These results indicate substantial gene-expression differences between colorectal tumour and matched normal tissue.

### Pathway enrichment

A total of **25 Hallmark pathways** were significantly enriched at an adjusted p-value below 0.05.

Prominent positively enriched pathways included:

- E2F Targets
- MYC Targets V1 and V2
- G2M Checkpoint
- mTORC1 Signalling
- Unfolded Protein Response

Prominent negatively enriched pathways included:

- Oxidative Phosphorylation
- Adipogenesis
- Fatty Acid Metabolism

The enrichment patterns suggest changes in cell-cycle regulation, proliferation-associated programmes and metabolic processes in tumour tissue.

### Machine-learning results

The logistic-regression pipeline achieved the following cross-validation results:

| Metric | Result |
|---|---:|
| Accuracy | 1.00 |
| Precision | 1.00 |
| Recall | 1.00 |
| F1-score | 1.00 |
| ROC-AUC | 1.00 |

The observed ROC-AUC was 1.00. In the patient-level permutation test, none of the 1,000 permuted results reached the observed ROC-AUC, giving an empirical p-value of 0.001.

These results show strong separation between tumour and normal samples within this dataset. However, the cohort contains only 24 matched patients, and each cross-validation test fold contained just four or five samples. The results should therefore be considered exploratory rather than evidence of generalisable or clinical diagnostic performance.

## Selected figures

### Differential expression

![Volcano plot](figures/TCGA_COAD_volcano_plot.png)

*Volcano plot showing differential gene expression between colorectal tumour and normal tissue.*

### Principal Component Analysis

![PCA plot](figures/TCGA_COAD_PCA.png)

*PCA of the samples based on gene-expression profiles.*

### Sample-level expression heatmap

![Sample heatmap](figures/TCGA_COAD_sample_heatmap.png)

*Expression patterns across the selected samples using the most variable genes.*

### Hallmark pathway enrichment

![GSEA plot](figures/TCGA_COAD_Hallmark_GSEA.png)

*Hallmark gene-set enrichment results from the ranked differential-expression analysis.*

### Machine-learning evaluation

![Confusion matrix](figures/machine_learning_corrected/TCGA_COAD_ML_corrected_confusion_matrix.png)

*Confusion matrix from the patient-grouped cross-validation analysis.*

![Permutation test](figures/machine_learning_corrected/TCGA_COAD_ML_permutation_test.png)

*Permutation-test results comparing the observed ROC-AUC with scores obtained under permuted patient-level labels.*

## Tools and technologies

**R**

- DESeq2
- TCGAbiolinks
- tximport
- fgsea
- msigdbr
- ggplot2
- pheatmap
- dplyr
- AnnotationDbi
- org.Hs.eg.db

**Python**

- pandas
- NumPy
- SciPy
- scikit-learn
- matplotlib
- seaborn

**Data and analysis resources**

- The Cancer Genome Atlas (TCGA)
- Genomic Data Commons (GDC)
- MSigDB Hallmark gene sets

## Repository structure

```text
colorectal-cancer-transcriptomics/
├── data/
│   ├── metadata/
│   └── processed/
├── scripts/
│   ├── R/
│   └── python/
├── results/
│   ├── quality_control/
│   ├── differential_expression/
│   ├── enrichment/
│   └── machine_learning/
├── figures/
├── reports/
│   ├── TCGA_COAD_final_report.md
│   └── session-info.txt
├── references/
├── .gitignore
├── MANIFEST.txt
├── README.md
├── REPRODUCIBILITY.md
└── requirements.txt
```

## Reproducibility and project files

The repository contains the processed expression data, sample metadata, analysis scripts, result tables, figures and a detailed final report.

The `reports/TCGA_COAD_final_report.md` file provides a fuller account of the methods, results, interpretation and limitations.

The `reports/session-info.txt` file records the R environment and package information used during analysis.

Python dependencies are listed in `requirements.txt`. The R packages listed above must also be installed separately.

The analysis scripts are provided as individual workflow components. The repository does not include the original GDC download files or a single automated script that reproduces every step from raw downloads.

## Limitations

- The analysis is based on 24 matched patient pairs from one TCGA project.
- No independent external validation cohort was used.
- The machine-learning test folds were small, containing four or five samples each.
- The variance-stabilising transformation was calculated using all samples before cross-validation, although it did not use condition labels.
- The perfect classification metrics may reflect the strong separation in this selected dataset and should not be assumed to generalise to other cohorts.
- The machine-learning analysis is exploratory and does not establish clinical diagnostic utility.

## Conclusion

This project demonstrates an integrated RNA-sequencing analysis workflow applied to colorectal cancer data. It combines paired differential gene-expression analysis, pathway enrichment, data visualisation and exploratory machine learning.

The results identify substantial transcriptional differences between colorectal tumour and matched normal tissue, including enrichment of cell-cycle-associated pathways and changes in metabolic pathways.

The project provided practical experience in transcriptomic data processing, statistical analysis, biological interpretation, Python-based machine learning and reproducible computational research.

## Author

**Keith Menezes**

GitHub: [Keith260117](https://github.com/Keith260117)

Project repository: [colorectal-cancer-transcriptomics](https://github.com/Keith260117/colorectal-cancer-transcriptomics)
