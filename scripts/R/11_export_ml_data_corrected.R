
# ============================================================
# TCGA-COAD MACHINE LEARNING DATA EXPORT
# SCRIPT: 11_export_ml_data_corrected.R
#
# Uses design-independent variance stabilisation.
# Preserves all genes for fold-specific selection in Python.
# ============================================================

library(DESeq2)

# 1. Load original raw counts
count_matrix <- readRDS(
    "data/processed/TCGA_COAD_raw_count_matrix.rds"
)

# 2. Load metadata
sample_metadata <- read.csv(
    "data/metadata/TCGA_COAD_sample_metadata.csv",
    stringsAsFactors = FALSE
)

# 3. Prepare metadata
coldata <- data.frame(
    patient_id = factor(sample_metadata$patient_id),
    condition = factor(
        sample_metadata$condition,
        levels = c("Solid Tissue Normal", "Primary Tumor")
    )
)

rownames(coldata) <- sample_metadata$X

# 4. Match sample order
if (!all(rownames(coldata) %in% colnames(count_matrix))) {
    stop("Metadata samples do not match count matrix.")
}

count_matrix <- count_matrix[
    ,
    rownames(coldata),
    drop = FALSE
]

# 5. Create DESeq2 dataset
dds <- DESeqDataSetFromMatrix(
    countData = count_matrix,
    colData = coldata,
    design = ~ 1
)

# 6. Design-independent variance stabilisation
vsd <- vst(
    dds,
    blind = TRUE
)

# 7. Extract expression matrix
expression_matrix <- assay(vsd)

# 8. Transpose: samples in rows, genes in columns
expression_matrix <- t(expression_matrix)

# 9. Create machine learning dataset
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

# 10. Export without selecting genes
write.csv(
    ml_data,
    "data/processed/TCGA_COAD_ML_expression_corrected.csv",
    row.names = FALSE
)

# 11. Verify
cat("\nCorrected ML dataset exported successfully.\n")
cat("Samples:", nrow(ml_data), "\n")
cat("Gene features:", ncol(expression_matrix), "\n")
cat(
    "Unique patients:",
    length(unique(ml_data$patient_id)),
    "\n"
)

cat("\nSample distribution:\n")
print(table(ml_data$condition))

cat("\nOutput:\n")
cat("data/processed/TCGA_COAD_ML_expression_corrected.csv\n")
