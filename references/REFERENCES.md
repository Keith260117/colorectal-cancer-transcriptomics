# References

This document lists the primary publications and resources supporting the datasets, software packages and analytical methods used in the colorectal cancer transcriptomics project.

## 1. Dataset and cancer genomics

**1. The Cancer Genome Atlas Network. (2012).** Comprehensive molecular characterization of human colon and rectal cancer. *Nature, 487*, 330–337.

https://doi.org/10.1038/nature11252

Original comprehensive molecular characterisation study of colorectal cancer using genomic and transcriptomic data.

**2. Grossman, R. L., et al. (2016).** Toward a shared vision for cancer genomic data. *The New England Journal of Medicine, 375*(12), 1109–1112.

https://doi.org/10.1056/NEJMp1607591

Describes the development and role of the Genomic Data Commons (GDC) as a resource for cancer genomic data.

## 2. Data retrieval and RNA-seq processing

**3. Colaprico, A., et al. (2016).** TCGAbiolinks: An R/Bioconductor package for integrative analysis of TCGA data. *Nucleic Acids Research, 44*(8), e71.

https://doi.org/10.1093/nar/gkv1507

R/Bioconductor package used to query and retrieve TCGA data from the Genomic Data Commons.

**4. Dobin, A., et al. (2013).** STAR: Ultrafast universal RNA-seq aligner. *Bioinformatics, 29*(1), 15–21.

https://doi.org/10.1093/bioinformatics/bts635

Describes STAR, the RNA-seq alignment software associated with the STAR - Counts workflow used for the downloaded GDC gene-expression files. STAR was not independently run as part of this project's downstream analysis.

## 3. Differential gene expression

**5. Love, M. I., Huber, W., & Anders, S. (2014).** Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology, 15*, 550.

https://doi.org/10.1186/s13059-014-0550-8

Describes DESeq2, used for differential gene-expression analysis of the matched tumour and normal samples.

## 4. Gene set and pathway enrichment

**6. Korotkevich, G., Sukhov, V., & Sergushichev, A. (2019).** Fast gene set enrichment analysis. *bioRxiv*.

https://doi.org/10.1101/060012

Describes the fast gene set enrichment analysis approach implemented by the fgsea package. This is a preprint.

**7. Liberzon, A., et al. (2015).** The Molecular Signatures Database (MSigDB) hallmark gene set collection. *Cell Systems, 1*(6), 417–425.

https://doi.org/10.1016/j.cels.2015.12.004

Describes the Hallmark gene set collection used for pathway enrichment analysis.

## 5. Machine learning

**8. Pedregosa, F., et al. (2011).** Scikit-learn: Machine learning in Python. *Journal of Machine Learning Research, 12*, 2825–2830.

https://jmlr.org/papers/v12/pedregosa11a.html

Describes the Python machine-learning library used for preprocessing, feature selection, logistic regression and cross-validation.

## 6. Official data and software resources

- The Cancer Genome Atlas (TCGA): https://www.cancer.gov/ccg/research/genome-sequencing/tcga
- NCI Genomic Data Commons: https://portal.gdc.cancer.gov/
- TCGAbiolinks: https://bioconductor.org/packages/TCGAbiolinks/
- DESeq2: https://bioconductor.org/packages/DESeq2/
- fgsea: https://bioconductor.org/packages/fgsea/
- MSigDB: https://www.gsea-msigdb.org/gsea/msigdb/
- scikit-learn: https://scikit-learn.org/

---

*These references support the methods and resources used in this educational transcriptomic analysis. Software versions used during the project are documented separately in `reports/session-info.txt`.*