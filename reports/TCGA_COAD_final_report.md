# Transcriptomic Analysis of Colorectal Cancer: Differential Gene Expression, Pathway Enrichment and Exploratory Machine Learning

**Author:** Keith Menezes  
**Dataset:** TCGA-COAD (Colon Adenocarcinoma)  
**Analysis type:** RNA-seq transcriptomic analysis  
**Tools:** R, Bioconductor, Python and scikit-learn

---

## 1. Introduction

Colorectal cancer is a major cause of cancer-related morbidity and mortality worldwide. Understanding the molecular differences between tumour and normal tissue can provide insight into the biological processes associated with cancer development and progression.

RNA sequencing (RNA-seq) enables the investigation of gene-expression patterns across biological conditions. Differential gene-expression analysis can identify genes with different expression levels between tumour and normal tissue, while pathway enrichment analysis can highlight biological processes represented among these changes.

The Cancer Genome Atlas (TCGA) has generated extensive molecular and genomic datasets to support cancer research, including comprehensive molecular characterisation of colorectal cancer [1].

The purpose of this project was to investigate gene-expression differences between colorectal tumour and normal tissue using publicly available data from The Cancer Genome Atlas.

The project also explored whether gene-expression profiles could distinguish tumour samples from matched normal samples using a machine-learning classification approach.

### Research question

Can gene-expression profiles distinguish colorectal tumour tissue from matched normal colorectal tissue?

### Objectives

1. Retrieve and prepare publicly available TCGA-COAD gene-expression data.
2. Perform differential gene-expression analysis using DESeq2.
3. Visualise expression patterns using volcano plots, principal component analysis and heatmaps.
4. Identify enriched biological pathways using gene set enrichment analysis.
5. Explore tumour-versus-normal classification using logistic regression and patient-grouped cross-validation.
6. Evaluate the classification results using a patient-level permutation test.

---

## 2. Materials and Methods

### 2.1 Data source and sample selection

The dataset was obtained from The Cancer Genome Atlas Colon Adenocarcinoma project (TCGA-COAD) through the National Cancer Institute's Genomic Data Commons (GDC), a repository developed to facilitate access to cancer genomic data [1, 2].

Data were retrieved using the TCGAbiolinks R package, which provides an interface for querying and downloading TCGA data from the GDC [3].

The selected data consisted of gene-expression quantification files generated through the GDC STAR - Counts workflow. These processed gene-count files were used as the input for downstream analysis. The GDC workflow uses STAR-based RNA-seq processing [4]. Raw FASTQ sequencing files were not independently processed as part of this TCGA analysis.

The initial GDC query included primary tumour and solid tissue normal samples. Sample selection was performed to obtain matched tumour and normal samples from the same patients.

The final dataset consisted of:

| Sample category | Number |
|---|---:|
| Primary tumour | 24 |
| Solid tissue normal | 24 |
| Total samples | 48 |
| Unique matched patients | 24 |

Each patient contributed one primary tumour sample and one corresponding normal tissue sample.

The resulting count matrix contained 60,660 gene-level rows and 48 sample columns before filtering.

### 2.2 Data preparation and quality control

Gene-count files were imported and combined into a gene-by-sample count matrix.

The unstranded gene-count column from the GDC STAR - Counts files was used for differential-expression analysis.

The sample metadata included patient identifiers and sample conditions. Patient identifiers were used to maintain the pairing between tumour and normal samples.

Genes with very low expression were filtered before differential-expression analysis.

After filtering, 39,814 genes were retained for the DESeq2 analysis.

The final count matrix and sample metadata were saved for subsequent analysis.

### 2.3 Differential gene-expression analysis

Differential gene-expression analysis was performed using the DESeq2 package in R [5].

A paired experimental design was used:

`~ patient_id + condition`

This design accounts for patient-specific differences when comparing tumour and normal tissue from the same individuals.

The condition factor was defined with solid tissue normal as the reference level and primary tumour as the comparison condition.

Consequently:

- Positive log2 fold-change values indicate higher expression in tumour tissue.
- Negative log2 fold-change values indicate lower expression in tumour tissue.

Genes were considered statistically significant when the adjusted p-value was below 0.05.

A more stringent threshold of an adjusted p-value below 0.05 and an absolute log2 fold change of at least 1 was used to identify the reported upregulated and downregulated gene sets.

Differential-expression results were visualised using a volcano plot.

### 2.4 Gene annotation and pathway enrichment

Gene identifiers were annotated using the `org.Hs.eg.db` annotation database.

Gene set enrichment analysis was performed using the fgsea package [6] and the Molecular Signatures Database (MSigDB) Hallmark gene-set collection [7].

Genes were ranked using their differential-expression statistics.

Pathways were considered significantly enriched when their adjusted p-value was below 0.05.

The Normalised Enrichment Score (NES) was used to interpret enrichment direction:

- Positive NES: enrichment towards genes with higher expression in tumour tissue.
- Negative NES: enrichment towards genes with higher expression in normal tissue.

### 2.5 Exploratory machine-learning analysis

Machine learning was used to explore whether gene-expression profiles could distinguish primary tumour samples from normal tissue samples.

The analysis used variance-stabilised expression data and logistic regression implemented in Python using scikit-learn [8].

The dataset consisted of 48 samples from 24 patients.

A pipeline was constructed containing:

1. Median-value imputation.
2. Removal of zero-variance features.
3. Univariate feature selection using ANOVA F-statistics.
4. Standardisation of selected features.
5. Logistic regression classification.

The feature-selection step retained the 50 highest-scoring gene features within each training fold.

StratifiedGroupKFold cross-validation was used to maintain class balance while grouping samples by patient.

This ensured that tumour and normal samples from the same patient were not distributed between training and testing folds.

### 2.6 Permutation testing

A patient-level permutation test was conducted to assess whether the observed classification performance was greater than expected under randomly reassigned condition labels.

The tumour and normal labels were swapped together within each patient pair, preserving the paired structure and class balance.

A total of 1,000 permutations were performed.

The observed ROC-AUC was compared with the distribution of ROC-AUC values obtained from the permuted datasets.

The empirical p-value was calculated using the permutation results with a correction of one added to the numerator and denominator.

### 2.7 Software and computational environment

The analysis was performed using:

| Software | Version |
|---|---|
| macOS | Sonoma 14.3.1 |
| R | 4.4.2 |
| Python | 3.11 |
| Bioconductor | 3.20 |
| Git | 2.39.3 |

Important R packages included DESeq2, TCGAbiolinks, fgsea, msigdbr, ggplot2 and org.Hs.eg.db.

Important Python packages included pandas, NumPy, SciPy, scikit-learn, matplotlib and seaborn.

Additional software and package information is documented in `reports/session-info.txt`.

---

## 3. Results

### 3.1 Differential gene expression

Following low-expression filtering, 39,814 genes were retained for differential-expression analysis.

Using an adjusted p-value threshold of 0.05, 15,574 genes were identified as statistically significant.

Applying the additional absolute log2 fold-change threshold of at least 1 identified 8,063 genes:

| Differential-expression category | Number of genes |
|---|---:|
| Upregulated in tumour | 3,010 |
| Downregulated in tumour | 5,053 |
| Total | 8,063 |

Several genes showed substantial expression differences between tumour and normal tissue.

Examples among the most statistically significant results included:

| Gene | Log2 fold change | Adjusted p-value |
|---|---:|---:|
| KRT80 | +6.89 | 7.47 × 10⁻¹⁴¹ |
| TRIB3 | +3.54 | 2.95 × 10⁻¹²² |
| CA7 | -7.34 | 4.07 × 10⁻¹¹⁵ |
| SIM2 | +8.01 | 5.16 × 10⁻¹¹⁰ |
| ESM1 | +5.67 | 1.74 × 10⁻¹⁰⁷ |

Positive fold changes indicate higher expression in tumour tissue, whereas negative fold changes indicate lower expression.

### 3.2 Volcano plot

The volcano plot illustrates the relationship between log2 fold change and statistical significance.

Genes passing the adjusted p-value and fold-change thresholds were classified as upregulated or downregulated.

The plot showed substantial differences in gene-expression patterns between primary tumour and normal tissue.

**Figure 1. Differential gene-expression volcano plot**

![Volcano plot](../figures/TCGA_COAD_volcano_plot.png)

### 3.3 Principal component analysis

Principal component analysis (PCA) was performed to explore the overall variation in gene-expression profiles.

The PCA visualisation showed separation between primary tumour and normal tissue samples, indicating substantial differences in their transcriptomic profiles.

**Figure 2. Principal component analysis**

![PCA plot](../figures/TCGA_COAD_PCA.png)

### 3.4 Sample-level expression heatmap

A heatmap was generated using the 50 most variable genes to visualise expression patterns across the 48 samples.

The heatmap demonstrated distinct expression patterns across tumour and normal tissue samples.

**Figure 3. Sample-level expression heatmap**

![Sample heatmap](../figures/TCGA_COAD_sample_heatmap.png)

### 3.5 Hallmark pathway enrichment

Gene set enrichment analysis identified 25 significantly enriched Hallmark pathways at an adjusted p-value below 0.05.

Several pathways associated with cell proliferation and cancer-related biological activity showed positive enrichment scores.

Examples of positively enriched pathways included:

| Hallmark pathway | NES | Adjusted p-value |
|---|---:|---:|
| E2F targets | +3.32 | 5.00 × 10⁻⁴⁹ |
| MYC targets V1 | +3.14 | 1.32 × 10⁻⁴⁰ |
| G2M checkpoint | +2.98 | 6.47 × 10⁻³⁴ |
| MYC targets V2 | +2.91 | 6.54 × 10⁻¹⁹ |
| mTORC1 signalling | +2.30 | 1.49 × 10⁻¹⁴ |

These pathways are associated with cell-cycle regulation, proliferation and cellular growth.

Several pathways showed negative enrichment scores, including:

| Hallmark pathway | NES | Adjusted p-value |
|---|---:|---:|
| Oxidative phosphorylation | -2.12 | 9.86 × 10⁻¹² |
| Adipogenesis | -2.08 | 6.04 × 10⁻¹¹ |
| Fatty acid metabolism | -2.04 | 3.71 × 10⁻⁹ |

Negative enrichment scores indicate enrichment towards the normal tissue-associated expression profile.

**Figure 4. Hallmark pathway enrichment analysis**

![Hallmark GSEA](../figures/TCGA_COAD_Hallmark_GSEA.png)

### 3.6 Machine-learning classification

Logistic regression was used to explore the ability of gene-expression profiles to distinguish tumour from normal tissue.

The model was evaluated using five-fold stratified group cross-validation, with patient identifiers used as grouping variables.

The observed results were:

| Metric | Result |
|---|---:|
| Accuracy | 1.00 |
| Precision | 1.00 |
| Recall | 1.00 |
| F1-score | 1.00 |
| ROC-AUC | 1.00 |

All five test folds achieved an accuracy of 1.00.

The confusion matrix showed that all samples were correctly classified in the cross-validation predictions.

**Figure 5. Machine-learning confusion matrix**

![Confusion matrix](../figures/machine_learning_corrected/TCGA_COAD_ML_corrected_confusion_matrix.png)

### 3.7 Permutation testing

A total of 1,000 patient-level permutations were performed.

The observed ROC-AUC was 1.00.

The permutation distribution produced the following results:

| Permutation statistic | Result |
|---|---:|
| Number of permutations | 1,000 |
| Observed ROC-AUC | 1.000 |
| Mean permuted ROC-AUC | 0.4956 |
| Minimum permuted ROC-AUC | 0.0990 |
| Maximum permuted ROC-AUC | 0.8733 |
| Empirical p-value | 0.0010 |

None of the 1,000 permuted ROC-AUC values reached or exceeded the observed ROC-AUC.

The empirical p-value was therefore 0.001 using the plus-one correction.

This suggests that the observed classification performance was unlikely to arise from random reassignment of the patient-pair labels under the permutation procedure.

**Figure 6. Patient-level permutation test**

![Permutation test](../figures/machine_learning_corrected/TCGA_COAD_ML_permutation_test.png)

---

## 4. Discussion

The analysis identified substantial differences in gene-expression profiles between colorectal tumour tissue and matched normal tissue.

The differential-expression analysis identified 8,063 genes passing both the adjusted p-value and fold-change thresholds.

Pathway enrichment analysis highlighted increased representation of E2F targets, MYC targets and G2M checkpoint pathways in tumour-associated expression patterns. These findings are consistent with increased cell-cycle and proliferative activity.

Conversely, oxidative phosphorylation, adipogenesis and fatty acid metabolism showed enrichment towards the normal tissue-associated expression profile.

The exploratory machine-learning analysis achieved perfect classification metrics across the five patient-grouped cross-validation folds.

The patient-level permutation test also produced a low empirical p-value, indicating that the observed separation was unlikely to result from random label assignment under the tested procedure.

However, these results must be interpreted cautiously.

The dataset contains only 24 matched patient pairs, and each cross-validation test fold contained approximately four or five samples. Consequently, the performance estimates may be unstable and may not generalise to other patient populations.

Furthermore, variance-stabilising transformation was calculated once using all 48 samples before cross-validation. Although this transformation did not use condition labels, it means that preprocessing was not entirely independent between training and testing folds.

The permutation test evaluates the strength of the observed association within this dataset. It does not establish external generalisability or clinical diagnostic performance.

---

## 5. Limitations

Several limitations should be considered when interpreting the results.

1. **Small cohort size:** The analysis included only 24 matched patient pairs, limiting the statistical power and generalisability of the machine-learning evaluation.

2. **Lack of external validation:** The classification model was not evaluated using an independent external dataset.

3. **Preprocessing across samples:** Variance-stabilising transformation was calculated once across all 48 samples before cross-validation. Although condition labels were not used in this transformation, the procedure was not fully fold-independent.

4. **Exploratory machine learning:** Perfect classification metrics should not be interpreted as evidence of clinical diagnostic performance.

5. **Data processing scope:** The project used processed STAR gene-count files retrieved from GDC rather than independently processing raw FASTQ sequencing files.

6. **Biological interpretation:** Enrichment results indicate associations with gene-expression patterns and do not independently establish causal biological mechanisms.

Future work could include a larger cohort, independent validation datasets and a fully fold-independent preprocessing workflow.

---

## 6. Conclusion

This project demonstrated a computational workflow for investigating colorectal cancer transcriptomic data using R and Python.

Differential-expression analysis identified substantial gene-expression differences between matched tumour and normal tissue samples.

Hallmark pathway enrichment highlighted biological patterns associated with cell-cycle regulation, proliferation and metabolic processes.

Exploratory machine-learning analysis achieved perfect classification performance within the evaluated cross-validation folds, and patient-level permutation testing supported the observation that the classification signal was unlikely to arise from random label reassignment.

Nevertheless, the small sample size, absence of external validation and preprocessing limitations mean that these findings should be considered exploratory.

Overall, the project provided practical experience in public cancer transcriptomic data retrieval, gene-expression analysis, pathway enrichment, statistical evaluation, machine learning and reproducible computational research.

---

## 7. Reproducibility and data availability

The analysis scripts, processed data files, sample metadata, result tables and figures are organised within the project repository.

The reproducibility instructions are provided in `REPRODUCIBILITY.md`.

The original TCGA-COAD data can be accessed through the National Cancer Institute's Genomic Data Commons:

https://portal.gdc.cancer.gov/

The complete project is available on GitHub:

https://github.com/Keith260117/colorectal-cancer-transcriptomics

---

## 8. References

Full bibliographic details and DOI links for the publications and software resources cited in this report are provided in [REFERENCES.md](../references/REFERENCES.md).

The numbered references correspond to the following sources:

1. The Cancer Genome Atlas Network (2012) — Comprehensive molecular characterisation of human colon and rectal cancer.
2. Grossman et al. (2016) — Toward a shared vision for cancer genomic data.
3. Colaprico et al. (2016) — TCGAbiolinks.
4. Dobin et al. (2013) — STAR: Ultrafast universal RNA-seq aligner.
5. Love et al. (2014) — DESeq2.
6. Korotkevich et al. (2019) — Fast gene set enrichment analysis.
7. Liberzon et al. (2015) — MSigDB Hallmark gene-set collection.
8. Pedregosa et al. (2011) — Scikit-learn.

---

**Author:** Keith Menezes  
**Project:** Colorectal Cancer Transcriptomic Analysis  
**Repository:** https://github.com/Keith260117/colorectal-cancer-transcriptomics