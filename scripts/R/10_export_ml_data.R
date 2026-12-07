
# ============================================================
# PROJECT: COLORECTAL CANCER TRANSCRIPTOMIC ANALYSIS
# DATASET: TCGA-COAD
# SCRIPT: 10_export_ml_data.R
#
# PURPOSE:
# Export all variance-stabilised gene expression values
# for patient-level machine learning in Python.
#
# Feature selection will be performed inside Python
# cross-validation folds to avoid data leakage.
# ============================================================

library(DESeq2)

# 1. LOAD RAW COUNT MATRIX

count_matrix <- readRDS(
    "data/processed/TCGA_COAD_raw_count_matrix.rds"
)

# 2. LOAD SAMPLE METADATA

sample_metadata <- read.csv(
    "data/metadata/TCGA_COAD_sample_metadata.csv",
    stringsAsFactors = FALSE
)

# 3. PREPARE METADATA

coldata <- data.frame(
    patient_id = factor(sample_metadata$patient_id),
    condition = factor(
        sample_metadata$condition,
        levels = c("Solid Tissue Normal", "Primary Tumor")
    )
)

rownames(coldata) <- sample_metadata$X

# 4. MATCH SAMPLE ORDER

if (!all(rownames(coldata) %in% colnames(count_matrix))) {
    stop("Some metadata samples are missing from the count matrix.")
}

count_matrix <- count_matrix[
    ,
    rownames(coldata),
    drop = FALSE
]

# 5. CREATE DESEQ2 DATASET

dds <- DESeqDataSetFromMatrix(
    countData = count_matrix,
    colData = coldata,
    design = ~ patient_id + condition
)

# 6. VARIANCE STABILISING TRANSFORMATION

vsd <- vst(
    dds,
    blind = FALSE
)

# 7. EXTRACT ALL NORMALISED EXPRESSION VALUES

expression_matrix <- assay(vsd)

# 8. TRANSPOSE MATRIX
# Rows = samples
# Columns = genes

expression_matrix <- t(expression_matrix)

# 9. CREATE MACHINE LEARNING DATASET

ml_data <- data.frame(
    sample_id = rownames(expression_matrix),
    patient_id = as.character(
        coldata[rownames(expression_matrix), "patient_id"]
    ),
    condition = as.character(
        coldata[rownames(expression_matrix), "condition"]
    ),
    expression_matrix,
    check.names = FALSE
)

# 10. EXPORT FULL DATASET

write.csv(
    ml_data,
    "data/processed/TCGA_COAD_ML_expression_all_genes.csv",
    row.names = FALSE
)

# 11. VERIFY EXPORT

cat("\nFull machine learning dataset exported successfully.\n")

cat("Number of samples:", nrow(ml_data), "\n")

cat("Number of gene features:", ncol(expression_matrix), "\n")

cat(
    "Number of unique patients:",
    length(unique(ml_data$patient_id)),
    "\n"
)

cat("\nSample distribution:\n")
print(table(ml_data$condition))

cat("\nOutput file:\n")
cat("data/processed/TCGA_COAD_ML_expression_all_genes.csv\n")
