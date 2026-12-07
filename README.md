# Transcriptomic Analysis of Colorectal Cancer

## Project Overview

This project investigates gene expression differences between colorectal tumour tissue and normal colorectal tissue using publicly available RNA-sequencing data from The Cancer Genome Atlas (TCGA-COAD).

The analysis combines differential gene expression, pathway enrichment, exploratory data visualization and machine learning to identify transcriptional patterns associated with colorectal cancer.

**Research question:** Can gene expression profiles distinguish colorectal tumour tissue from matched normal colorectal tissue?

## Dataset

- **Source:** The Cancer Genome Atlas (TCGA)
- **Project:** TCGA-COAD (Colon Adenocarcinoma)
- **Data type:** RNA-sequencing gene expression counts
- **Total samples:** 48
- **Primary tumour samples:** 24
- **Solid tissue normal samples:** 24
- **Matched patients:** 24

The analysis uses matched tumour and normal samples from the same patients.

## Methods and Analysis

### 1. Data Processing
- Retrieved gene expression data through the GDC Data Portal using TCGAbiolinks.
- Imported STAR gene count files.
- Constructed a gene expression count matrix.
- Prepared sample metadata and matched patient information.

### 2. Differential Gene Expression
- Used DESeq2 for differential expression analysis.
- Applied a paired statistical design accounting for patient identity.
- Identified significantly differentially expressed genes.
- Annotated gene identifiers with gene symbols.

### 3. Pathway Enrichment
- Performed Gene Set Enrichment Analysis (GSEA).
- Used MSigDB Hallmark gene sets.
- Applied fgsea to identify enriched biological pathways.

### 4. Exploratory Data Visualization
- Principal Component Analysis (PCA).
- Sample-level expression heatmap.
- Differential expression volcano plot.
- Hallmark pathway enrichment visualization.

### 5. Exploratory Machine Learning
- Developed a logistic regression classification pipeline using Python and scikit-learn.
- Used patient-grouped cross-validation to prevent samples from the same patient appearing in both training and testing folds.
- Applied feature selection within the cross-validation pipeline.
- Evaluated classification using accuracy, precision, recall, F1-score and ROC-AUC.
- Conducted a patient-level permutation test with 1,000 permutations.

## Key Results

### Differential Expression

- 39,814 genes retained for differential expression analysis.
- 15,574 genes had an adjusted p-value below 0.05.
- 8,063 genes had an adjusted p-value below 0.05 and an absolute log2 fold change of at least 1.
- 3,010 genes were upregulated in tumour samples.
- 5,053 genes were downregulated in tumour samples.

### Pathway Enrichment

A total of 25 Hallmark pathways were significantly enriched (adjusted p-value below 0.05).

Notable positively enriched pathways:
- E2F Targets
- MYC Targets V1 and V2
- G2M Checkpoint
- mTORC1 Signalling
- Unfolded Protein Response

Notable negatively enriched pathways:
- Oxidative Phosphorylation
- Adipogenesis
- Fatty Acid Metabolism

### Machine Learning

The logistic regression model achieved the following cross-validation results:

| Metric | Result |
|---|---:|
| Accuracy | 1.00 |
| Precision | 1.00 |
| Recall | 1.00 |
| F1-score | 1.00 |
| ROC-AUC | 1.00 |

The observed ROC-AUC was 1.00. None of the 1,000 permuted results reached the observed ROC-AUC, giving an empirical p-value of 0.001.

These results indicate strong separation of tumour and normal samples within this dataset. They should not be interpreted as evidence of clinical diagnostic performance.

## Technologies Used

**R**
- DESeq2
- TCGAbiolinks
- tximport
- fgsea
- msigdbr
- ggplot2
- pheatmap
- dplyr

**Python**
- pandas
- NumPy
- scikit-learn
- matplotlib
- seaborn

## Project Structure

```text
colorectal-cancer-transcriptomics/
├── data/
│   ├── raw/
│   ├── processed/
│   └── metadata/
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
│   ├── sessions-info.txt
│   └── TCGA_COAD_final_report.md
└── README.md
```

## Limitations

- The analysis uses a relatively small cohort of 24 matched patients.
- All samples originate from one TCGA project.
- Independent external validation was not performed.
- The variance-stabilizing transformation for machine learning was calculated using all 48 samples before cross-validation. Although this transformation did not use condition labels, preprocessing was therefore not entirely independent across folds.
- Each cross-validation test fold contained only four or five samples.
- The perfect classification results should be interpreted cautiously.
- The machine learning analysis is exploratory and does not establish clinical diagnostic utility.

## Conclusion

This project demonstrates an RNA-sequencing analysis workflow integrating differential gene expression, pathway enrichment, exploratory visualization and machine learning.

The results reveal substantial transcriptional differences between colorectal tumour and matched normal tissue, including enrichment of cell-cycle-related pathways and changes in metabolic pathways.

The project provided practical experience in transcriptomic data processing, statistical analysis, biological interpretation and reproducible computational workflows.

## Data Source

The Cancer Genome Atlas (TCGA): https://portal.gdc.cancer.gov/

Project: TCGA-COAD

## Author

Keith Menezes

GitHub: https://github.com/Keith260117