# Transcriptomic Analysis of Colorectal Cancer
## Differential Gene Expression, Pathway Enrichment and Exploratory Machine Learning

### Abstract

Colorectal cancer is associated with substantial changes in gene-expression patterns that influence cellular proliferation, metabolism and other biological processes. This project investigated differences between colorectal tumour and normal tissue using publicly available RNA-sequencing data from The Cancer Genome Atlas (TCGA-COAD).

A paired analysis of 24 patients was performed using DESeq2 to identify differentially expressed genes. Gene set enrichment analysis (GSEA) was conducted using the MSigDB Hallmark collection. Principal component analysis (PCA) and sample clustering were used to explore expression patterns. An exploratory machine-learning classification pipeline was also developed using logistic regression and patient-level cross-validation.

The differential-expression analysis identified 15,574 genes with statistically significant adjusted p-values. Pathway analysis identified 25 significantly enriched Hallmark pathways. Tumour samples showed enrichment of cell-cycle, MYC, E2F and DNA-repair-related pathways, while several metabolic pathways were enriched towards normal tissue. The exploratory classifier achieved an ROC-AUC of 1.00, with a permutation-test empirical p-value of 0.001.

These findings demonstrate substantial transcriptomic differences between tumour and normal colorectal tissue within this cohort. The small sample size, single-cohort design and preprocessing limitations mean that the machine-learning results should be interpreted as exploratory rather than evidence of clinical diagnostic performance.

---

### 1. Introduction

Colorectal cancer is a major cancer type in which changes in gene expression can reflect alterations in cellular growth, differentiation, metabolism and genomic maintenance.

RNA sequencing (RNA-seq) provides a method for examining gene-expression patterns across thousands of genes simultaneously. Computational analysis of RNA-seq data can help identify genes and biological pathways that differ between tumour and normal tissue.

The aim of this project was to investigate transcriptomic differences between colorectal tumour and normal tissue using publicly available TCGA-COAD data.

The main research question was:

**Can gene-expression patterns distinguish colorectal tumour tissue from normal colorectal tissue?**

The project also aimed to identify biologically relevant pathways associated with the observed expression differences and explore whether machine-learning methods could classify the two tissue groups.

### 2. Materials and Methods

#### 2.1 Data source and sample selection

RNA-sequencing gene-count data were obtained from The Cancer Genome Atlas Colon Adenocarcinoma project (TCGA-COAD) through the Genomic Data Commons.

The analysis focused on primary tumour and solid tissue normal samples.

A matched-patient design was used to reduce the influence of between-patient variability.

The final dataset contained:

- 24 primary tumour samples.
- 24 solid tissue normal samples.
- 24 matched patients.
- 48 total samples.

Gene-expression counts were obtained from the STAR gene-count workflow. Unstranded raw counts were used for differential-expression analysis.

#### 2.2 Differential gene-expression analysis

Differential gene expression was analysed using DESeq2 in R.

Genes with insufficient expression were filtered before statistical analysis. A paired experimental design was used:

`~ patient_id + condition`

Solid tissue normal samples were used as the reference condition, allowing positive log2 fold changes to represent higher expression in tumour tissue.

Genes were considered statistically significant when their Benjamini-Hochberg adjusted p-value was below 0.05.

A more stringent threshold combining adjusted p-value below 0.05 and absolute log2 fold change of at least 1 was also used to identify genes with larger expression differences.

#### 2.3 Gene annotation and pathway enrichment

Gene identifiers were annotated with corresponding gene symbols.

Gene set enrichment analysis was performed using the fgsea package and the MSigDB Hallmark gene-set collection.

Genes were ranked using their differential-expression statistics. Enrichment was assessed using normalized enrichment scores (NES) and adjusted p-values.

Positive NES values indicated enrichment towards tumour-associated expression, while negative NES values indicated enrichment towards normal-associated expression.

Pathways with adjusted p-values below 0.05 were considered statistically significant.

#### 2.4 Exploratory expression analysis

Variance-stabilizing transformation was applied to the expression-count data.

Principal component analysis was used to explore overall sample-level expression variation.

A sample clustering heatmap was generated using the 50 most variable genes to investigate similarities and differences between samples.

#### 2.5 Machine-learning analysis

An exploratory binary classification model was developed using Python and scikit-learn.

The classification task involved distinguishing primary tumour samples from solid tissue normal samples.

The dataset contained 60,660 gene-expression features before preprocessing.

The machine-learning pipeline included:

- Median imputation.
- Removal of constant features.
- Selection of the 50 highest-scoring features using SelectKBest.
- Standard scaling.
- Logistic regression with class balancing.

A five-fold StratifiedGroupKFold strategy was used, with patient identifiers serving as groups. This ensured that samples belonging to the same patient were not divided between training and testing folds.

Feature selection and model fitting were performed within each training fold.

#### 2.6 Permutation testing

A permutation test with 1,000 iterations was performed to evaluate whether classification performance exceeded that expected from randomised labels.

Labels were randomly flipped within matched patient pairs, preserving the paired structure of the dataset.

The empirical p-value was calculated by comparing the observed ROC-AUC with the distribution of ROC-AUC values obtained from the permuted datasets.

### 3. Results

#### 3.1 Differential gene expression

After filtering, 39,814 genes were included in the differential-expression analysis.

A total of 15,574 genes had adjusted p-values below 0.05.

Using the additional absolute log2 fold-change threshold of 1, 8,063 genes were identified:

- 3,010 upregulated genes.
- 5,053 downregulated genes.

Among the genes with the strongest statistical evidence of differential expression were:

| Gene | Log2 fold change | Direction |
|---|---:|---|
| KRT80 | +6.89 | Upregulated |
| TRIB3 | +3.54 | Upregulated |
| CA7 | -7.34 | Downregulated |
| SIM2 | +8.01 | Upregulated |
| ESM1 | +5.67 | Upregulated |
| OTOP2 | -9.78 | Downregulated |
| CDH3 | +6.16 | Upregulated |
| OSBPL3 | +2.05 | Upregulated |
| CLEC3B | -4.21 | Downregulated |
| BEST4 | -5.99 | Downregulated |

These findings demonstrate substantial expression differences between tumour and normal colorectal tissue.

#### 3.2 Hallmark pathway enrichment

GSEA identified 25 significantly enriched Hallmark pathways.

Several pathways showed strong positive enrichment scores towards tumour-associated expression.

The leading positively enriched pathways included:

| Pathway | Normalized enrichment score |
|---|---:|
| E2F targets | +3.32 |
| MYC targets V1 | +3.14 |
| G2M checkpoint | +2.98 |
| MYC targets V2 | +2.91 |
| Unfolded protein response | +2.48 |
| mTORC1 signalling | +2.30 |
| DNA repair | +2.14 |

These results indicate increased representation of gene-expression programmes associated with cell-cycle regulation, proliferation, cellular stress responses and DNA repair in tumour samples.

Several pathways showed negative enrichment scores, indicating enrichment towards normal-associated expression:

| Pathway | Normalized enrichment score |
|---|---:|
| Oxidative phosphorylation | -2.12 |
| Adipogenesis | -2.08 |
| Fatty acid metabolism | -2.04 |

These findings suggest differences in metabolic gene-expression programmes between tumour and normal tissue.

#### 3.3 Principal component analysis and sample clustering

PCA was performed to examine overall variation in gene-expression profiles.

The PCA plot showed separation between tumour and normal samples, suggesting that the two tissue groups had distinct expression profiles.

A sample-level heatmap generated using the 50 most variable genes also showed broad clustering patterns corresponding to tumour and normal tissue groups.

Together, these exploratory visualisations support the differential-expression findings.

#### 3.4 Machine-learning classification

Logistic regression was evaluated using five-fold patient-grouped cross-validation.

The model achieved the following overall results:

| Metric | Result |
|---|---:|
| Accuracy | 1.00 |
| Precision | 1.00 |
| Recall | 1.00 |
| F1-score | 1.00 |
| ROC-AUC | 1.00 |

The model achieved perfect classification performance across the five cross-validation folds.

These results indicate that the selected expression features strongly distinguished tumour from normal samples in this dataset. However, the small number of patients and single-cohort design limit the generalisability of this performance.

#### 3.5 Permutation testing

The permutation test was performed using 1,000 iterations.

The results were:

| Measurement | Result |
|---|---:|
| Observed ROC-AUC | 1.0000 |
| Mean permuted ROC-AUC | 0.4956 |
| Minimum permuted ROC-AUC | 0.0990 |
| Maximum permuted ROC-AUC | 0.8733 |
| Number of permutations | 1,000 |
| Empirical p-value | 0.001 |

None of the 1,000 permuted datasets achieved an ROC-AUC equal to or greater than the observed ROC-AUC.

This suggests that the observed classification performance was unlikely to arise from random assignment of tumour and normal labels under the permutation procedure used.

### 4. Discussion

The analysis identified substantial transcriptomic differences between colorectal tumour and normal tissue.

The enrichment of E2F targets, MYC targets and G2M checkpoint pathways suggests that tumour-associated expression profiles contained strong cell-cycle and proliferation-related signals.

The enrichment of DNA-repair-related genes also indicates differences in genomic maintenance programmes between the two tissue groups.

In contrast, the negative enrichment scores for oxidative phosphorylation and fatty acid metabolism suggest differences in metabolic gene-expression patterns.

The PCA and clustering results provided additional exploratory evidence that tumour and normal samples had distinguishable expression profiles.

The machine-learning analysis further demonstrated that expression features could separate the two groups within the available matched-patient cohort. The permutation test provided additional evidence that the observed classification performance was associated with the original labels rather than randomised labels.

Nevertheless, these findings should be interpreted cautiously. The analysis involved only 24 matched patients from one TCGA project. Furthermore, the variance-stabilizing transformation used for machine learning was calculated once across all 48 samples before cross-validation. Although this transformation was performed without using the condition labels, it means that preprocessing was not fully independent within each validation fold.

The results therefore represent exploratory classification performance rather than independent validation.

### 5. Limitations

Several limitations should be considered:

1. **Sample size:** The analysis included only 24 matched patient pairs, limiting the statistical and machine-learning generalisability of the findings.

2. **Single-cohort analysis:** All samples originated from TCGA-COAD. Independent datasets were not used for external validation.

3. **Preprocessing:** The variance-stabilizing transformation for machine learning was calculated across all samples before cross-validation. Future work should incorporate preprocessing independently within each training fold.

4. **Classification performance:** Perfect cross-validation performance does not establish clinical diagnostic utility, particularly with a small dataset.

5. **Biological interpretation:** Gene-set enrichment reflects coordinated expression patterns and does not directly demonstrate changes in protein activity or functional pathway activation.

6. **Clinical relevance:** The project did not evaluate patient outcomes, treatment response or clinical diagnostic performance.

### 6. Conclusion

This project used publicly available RNA-sequencing data to investigate gene-expression differences between colorectal tumour and normal tissue.

The paired differential-expression analysis identified thousands of significantly altered genes, while pathway enrichment highlighted differences in cell-cycle regulation, MYC and E2F-associated programmes, DNA repair and metabolic processes.

PCA and sample clustering provided additional evidence of distinct expression patterns between the two tissue groups.

An exploratory logistic-regression model achieved an ROC-AUC of 1.00 in patient-grouped cross-validation. A 1,000-iteration permutation test produced an empirical p-value of 0.001.

Overall, the project demonstrates the application of RNA-seq data processing, statistical analysis, pathway enrichment, visualisation and exploratory machine learning to a cancer transcriptomics dataset.

Further work using larger independent cohorts and fully fold-specific preprocessing would be required to assess the reproducibility and generalisability of these findings.

### 7. Software and Data Resources

- The Cancer Genome Atlas (TCGA), Colon Adenocarcinoma project (TCGA-COAD).
- Genomic Data Commons (GDC).
- R and Bioconductor.
- DESeq2.
- fgsea.
- MSigDB Hallmark gene sets.
- Python.
- pandas and NumPy.
- scikit-learn.
- Matplotlib and Seaborn.
