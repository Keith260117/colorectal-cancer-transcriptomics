
# ============================================================
# PROJECT: COLORECTAL CANCER TRANSCRIPTOMIC ANALYSIS
# DATASET: TCGA-COAD
# SCRIPT: 08_pca_analysis.R
#
# PURPOSE:
# Visualise sample-level gene expression patterns using PCA.
#
# METHOD:
# Principal Component Analysis (PCA)
# ============================================================

# 1. LOAD REQUIRED PACKAGES
library(DESeq2)
library(ggplot2)

# 2. LOAD PROCESSED COUNT MATRIX
count_matrix <- readRDS(
    "data/processed/TCGA_COAD_raw_count_matrix.rds"
)

# 3. LOAD SAMPLE METADATA
sample_metadata <- read.csv(
    "data/metadata/TCGA_COAD_sample_metadata.csv",
    stringsAsFactors = FALSE
)

# 4. PREPARE SAMPLE METADATA
coldata <- data.frame(
    patient_id = factor(sample_metadata$patient_id),
    condition = factor(
        sample_metadata$condition,
        levels = c("Solid Tissue Normal", "Primary Tumor")
    )
)

# Use patient IDs as sample row names
rownames(coldata) <- sample_metadata$X

# 5. MATCH COUNT MATRIX AND METADATA
count_matrix <- count_matrix[, rownames(coldata)]

# 6. CREATE DESEQ2 DATASET
dds <- DESeqDataSetFromMatrix(
    countData = count_matrix,
    colData = coldata,
    design = ~ patient_id + condition
)

# 7. APPLY VARIANCE STABILISING TRANSFORMATION
vsd <- vst(dds, blind = FALSE)

# 8. PERFORM PCA
pca_data <- plotPCA(
    vsd,
    intgroup = "condition",
    returnData = TRUE
)

percent_variance <- round(
    100 * attr(pca_data, "percentVar")
)

# 9. GENERATE PCA PLOT
pca_plot <- ggplot(
    pca_data,
    aes(
        x = PC1,
        y = PC2,
        color = condition
    )
) +
    geom_point(
        size = 3,
        alpha = 0.8
    ) +
    labs(
        title = "PCA of TCGA-COAD Gene Expression",
        subtitle = "Primary Tumor vs Solid Tissue Normal",
        x = paste0("PC1: ", percent_variance[1], "% variance"),
        y = paste0("PC2: ", percent_variance[2], "% variance"),
        color = "Tissue Type"
    ) +
    theme_minimal() +
    theme(
        plot.title = element_text(
            size = 15,
            face = "bold"
        ),
        axis.title = element_text(face = "bold"),
        legend.title = element_text(face = "bold")
    )

# 10. DISPLAY PCA PLOT
print(pca_plot)

# 11. SAVE PCA PLOT
ggsave(
    filename = "figures/TCGA_COAD_PCA.png",
    plot = pca_plot,
    width = 9,
    height = 7,
    dpi = 300
)

# 12. SAVE PCA COORDINATES
write.csv(
    pca_data,
    "results/quality_control/TCGA_COAD_PCA_coordinates.csv",
    row.names = TRUE
)

# 13. COMPLETION MESSAGE
cat("PCA analysis completed.\n")
