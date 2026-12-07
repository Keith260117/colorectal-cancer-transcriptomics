
# ============================================================
# PROJECT: COLORECTAL CANCER TRANSCRIPTOMIC ANALYSIS
# DATASET: TCGA-COAD
# SCRIPT: 09_sample_heatmap.R
#
# PURPOSE:
# Visualise sample clustering based on gene expression.
#
# METHOD:
# Hierarchical clustering and heatmap
# ============================================================

# 1. LOAD PACKAGES
library(DESeq2)
library(pheatmap)

# 2. LOAD COUNT MATRIX
count_matrix <- readRDS(
    "data/processed/TCGA_COAD_raw_count_matrix.rds"
)

# 3. LOAD SAMPLE METADATA
sample_metadata <- read.csv(
    "data/metadata/TCGA_COAD_sample_metadata.csv",
    stringsAsFactors = FALSE
)

# 4. PREPARE METADATA
coldata <- data.frame(
    patient_id = factor(sample_metadata$patient_id),
    condition = factor(
        sample_metadata$condition,
        levels = c("Solid Tissue Normal", "Primary Tumor")
    )
)

rownames(coldata) <- sample_metadata$X

# 5. MATCH SAMPLE ORDER
count_matrix <- count_matrix[, rownames(coldata)]

# 6. CREATE DESEQ2 DATASET
dds <- DESeqDataSetFromMatrix(
    countData = count_matrix,
    colData = coldata,
    design = ~ patient_id + condition
)

# 7. VARIANCE STABILISING TRANSFORMATION
vsd <- vst(dds, blind = FALSE)

# 8. SELECT TOP 50 VARIABLE GENES
expression_matrix <- assay(vsd)

gene_variances <- apply(
    expression_matrix,
    1,
    var
)

top_genes <- names(
    sort(gene_variances, decreasing = TRUE)
)[1:50]

heatmap_matrix <- expression_matrix[top_genes, ]

# 9. SAMPLE ANNOTATIONS
annotation_col <- data.frame(
    Condition = coldata$condition
)

rownames(annotation_col) <- rownames(coldata)

# 10. GENERATE HEATMAP OBJECT
heatmap_result <- pheatmap(
    heatmap_matrix,
    scale = "row",
    clustering_distance_rows = "correlation",
    clustering_distance_cols = "correlation",
    clustering_method = "complete",
    annotation_col = annotation_col,
    show_rownames = FALSE,
    show_colnames = FALSE,
    fontsize = 10,
    main = "Top 50 Variable Genes in TCGA-COAD",
    silent = TRUE
)

# 11. SAVE HEATMAP AS PNG
png(
    filename = "figures/TCGA_COAD_sample_heatmap.png",
    width = 3000,
    height = 2200,
    res = 300
)

grid::grid.newpage()
grid::grid.draw(heatmap_result$gtable)

dev.off()

# 12. VERIFY OUTPUT
if (file.exists("figures/TCGA_COAD_sample_heatmap.png")) {
    cat("Heatmap PNG saved successfully.\n")
} else {
    stop("Heatmap PNG was not created.")
}

cat("Sample heatmap analysis completed.\n")
