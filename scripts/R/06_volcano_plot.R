
# ============================================================
# PROJECT: COLORECTAL CANCER TRANSCRIPTOMIC ANALYSIS
# DATASET: TCGA-COAD
# SCRIPT: 06_volcano_plot.R
#
# PURPOSE:
# Visualisation of differentially expressed genes between
# primary colorectal tumour tissue and normal tissue.
#
# ANALYSIS:
# DESeq2 differential expression results
#
# SIGNIFICANCE THRESHOLDS:
# Adjusted p-value < 0.05
# Absolute log2 fold change >= 1
# ============================================================


# 1. LOAD REQUIRED PACKAGES
# ------------------------------------------------------------

library(ggplot2)


# 2. LOAD DIFFERENTIAL EXPRESSION RESULTS
# ------------------------------------------------------------
# Import the annotated DESeq2 results generated previously.

res_df <- read.csv(
    "results/differential_expression/TCGA_COAD_DESeq2_annotated_results.csv",
    row.names = 1,
    check.names = FALSE
)


# 3. PREPARE DATA FOR VISUALISATION
# ------------------------------------------------------------
# Remove genes with missing adjusted p-values or fold changes.
# Remove zero adjusted p-values to avoid infinite values
# when calculating -log10(adjusted p-value).

volcano_data <- res_df

volcano_data <- volcano_data[
    !is.na(volcano_data$padj) &
    !is.na(volcano_data$log2FoldChange) &
    volcano_data$padj > 0,
]


# 4. CLASSIFY DIFFERENTIALLY EXPRESSED GENES
# ------------------------------------------------------------
# Upregulated:
# padj < 0.05 and log2 fold change >= 1
#
# Downregulated:
# padj < 0.05 and log2 fold change <= -1
#
# Not significant:
# Genes that do not meet both thresholds.

volcano_data$significance <- "Not significant"

volcano_data$significance[
    volcano_data$padj < 0.05 &
    volcano_data$log2FoldChange >= 1
] <- "Upregulated"

volcano_data$significance[
    volcano_data$padj < 0.05 &
    volcano_data$log2FoldChange <= -1
] <- "Downregulated"


# 5. SUMMARISE GENE CLASSIFICATIONS
# ------------------------------------------------------------

gene_summary <- table(volcano_data$significance)

print(gene_summary)


# 6. GENERATE VOLCANO PLOT
# ------------------------------------------------------------
# X-axis represents log2 fold change.
# Y-axis represents -log10 adjusted p-value.
#
# Red: significantly upregulated genes.
# Blue: significantly downregulated genes.
# Grey: genes not meeting significance thresholds.

volcano_plot <- ggplot(
    volcano_data,
    aes(
        x = log2FoldChange,
        y = -log10(padj),
        color = significance
    )
) +
    geom_point(
        alpha = 0.6,
        size = 1
    ) +
    scale_color_manual(
        values = c(
            "Upregulated" = "firebrick",
            "Downregulated" = "royalblue",
            "Not significant" = "grey70"
        )
    ) +
    scale_x_continuous(
        breaks = seq(-15, 15, by = 5)
    ) +
    geom_vline(
        xintercept = c(-1, 1),
        linetype = "dashed",
        color = "black"
    ) +
    geom_hline(
        yintercept = -log10(0.05),
        linetype = "dashed",
        color = "black"
    ) +
    coord_cartesian(
        xlim = c(-15, 15)
    ) +
    labs(
        title = "Differential Gene Expression in TCGA-COAD",
        subtitle = "Primary Tumor vs Solid Tissue Normal",
        x = "Log2 Fold Change",
        y = "-Log10 Adjusted P-value",
        color = "Expression Category"
    ) +
    theme_minimal() +
    theme(
        plot.title = element_text(
            size = 16,
            face = "bold"
        ),
        plot.subtitle = element_text(
            size = 11
        ),
        axis.text.x = element_text(
            size = 11,
            color = "black"
        ),
        axis.text.y = element_text(
            size = 11,
            color = "black"
        ),
        axis.title = element_text(
            size = 12,
            face = "bold"
        ),
        legend.title = element_text(
            face = "bold"
        ),
        plot.margin = margin(15, 25, 20, 25)
    )


# 7. DISPLAY VOLCANO PLOT
# ------------------------------------------------------------

print(volcano_plot)


# 8. SAVE VOLCANO PLOT
# ------------------------------------------------------------
# Export a high-resolution PNG image for the project report.

ggsave(
    filename = "figures/TCGA_COAD_volcano_plot.png",
    plot = volcano_plot,
    width = 10,
    height = 7,
    dpi = 300
)


# ============================================================
# END OF SCRIPT
# ============================================================
