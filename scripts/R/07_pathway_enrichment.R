
# ============================================================
# PROJECT: COLORECTAL CANCER TRANSCRIPTOMIC ANALYSIS
# DATASET: TCGA-COAD
# SCRIPT: 07_pathway_enrichment.R
#
# PURPOSE:
# Identify biological pathways associated with gene
# expression differences between tumour and normal tissue.
#
# METHOD:
# Gene Set Enrichment Analysis (GSEA)
#
# SOFTWARE:
# DESeq2, fgsea, msigdbr, ggplot2
#
# GENE SET COLLECTION:
# MSigDB Hallmark pathways
# ============================================================


# 1. LOAD REQUIRED PACKAGES

library(fgsea)
library(msigdbr)
library(ggplot2)


# 2. LOAD ANNOTATED DIFFERENTIAL EXPRESSION RESULTS

res_df <- read.csv(
    "results/differential_expression/TCGA_COAD_DESeq2_annotated_results.csv",
    row.names = 1,
    check.names = FALSE
)


# 3. PREPARE THE RANKED GENE LIST
#
# Use the DESeq2 Wald statistic to rank genes.
# This preserves both the direction and strength
# of differential expression.

ranked_genes <- res_df[
    !is.na(res_df$gene_symbol) &
    !is.na(res_df$stat) &
    is.finite(res_df$stat),
]

# Remove duplicated gene symbols.
# Keep the entry with the largest absolute statistic.

ranked_genes <- ranked_genes[
    order(abs(ranked_genes$stat), decreasing = TRUE),
]

ranked_genes <- ranked_genes[
    !duplicated(ranked_genes$gene_symbol),
]

# Create the named numeric ranking vector.

gene_ranks <- ranked_genes$stat
names(gene_ranks) <- ranked_genes$gene_symbol

gene_ranks <- sort(gene_ranks, decreasing = TRUE)

cat("Number of ranked genes:", length(gene_ranks), "\n")


# 4. LOAD MSIGDB HALLMARK GENE SETS
#
# The code supports both older and newer versions
# of the msigdbr package.

if ("collection" %in% names(formals(msigdbr::msigdbr))) {

    hallmark_sets <- msigdbr::msigdbr(
        species = "Homo sapiens",
        collection = "H"
    )

} else {

    hallmark_sets <- msigdbr::msigdbr(
        species = "Homo sapiens",
        category = "H"
    )

}


# 5. PREPARE PATHWAYS FOR FGSEA

pathways <- split(
    hallmark_sets$gene_symbol,
    hallmark_sets$gs_name
)

# Retain genes that are present in our ranked list.

pathways <- lapply(
    pathways,
    function(genes) intersect(genes, names(gene_ranks))
)


# 6. RUN GENE SET ENRICHMENT ANALYSIS

set.seed(123)

fgsea_results <- fgseaMultilevel(
    pathways = pathways,
    stats = gene_ranks,
    minSize = 15,
    maxSize = 500
)

# Sort pathways by adjusted p-value.

fgsea_results <- fgsea_results[
    order(fgsea_results$padj),
]

# Convert leading-edge genes to readable text.

fgsea_results$leadingEdge <- vapply(
    fgsea_results$leadingEdge,
    paste,
    collapse = ";",
    FUN.VALUE = character(1)
)


# 7. SAVE ENRICHMENT RESULTS

write.csv(
    as.data.frame(fgsea_results),
    "results/enrichment/TCGA_COAD_Hallmark_GSEA_results.csv",
    row.names = FALSE
)


# 8. IDENTIFY SIGNIFICANT PATHWAYS

significant_pathways <- fgsea_results[
    !is.na(fgsea_results$padj) &
    fgsea_results$padj < 0.05,
]

cat(
    "Number of significant pathways:",
    nrow(significant_pathways),
    "\n"
)


# 9. PREPARE TOP PATHWAYS FOR VISUALISATION

plot_data <- as.data.frame(significant_pathways)

if (nrow(plot_data) > 0) {

    plot_data <- plot_data[
        order(abs(plot_data$NES), decreasing = TRUE),
    ]

    plot_data <- head(plot_data, 20)

    plot_data$pathway <- factor(
        plot_data$pathway,
        levels = rev(plot_data$pathway)
    )


    # 10. GENERATE PATHWAY ENRICHMENT PLOT

    pathway_plot <- ggplot(
        plot_data,
        aes(
            x = NES,
            y = pathway,
            color = NES,
            size = -log10(padj)
        )
    ) +
        geom_point() +
        geom_vline(
            xintercept = 0,
            linetype = "dashed"
        ) +
        labs(
            title = "Hallmark Pathway Enrichment in TCGA-COAD",
            subtitle = "Significant pathways (adjusted p-value < 0.05)",
            x = "Normalized Enrichment Score (NES)",
            y = "Hallmark Pathway",
            color = "NES",
            size = "-Log10 Adjusted P-value"
        ) +
        theme_minimal() +
        theme(
            plot.title = element_text(
                size = 15,
                face = "bold"
            ),
            axis.text.y = element_text(size = 9),
            axis.title = element_text(face = "bold")
        )


    # 11. DISPLAY PATHWAY ENRICHMENT PLOT

    print(pathway_plot)


    # 12. SAVE PATHWAY ENRICHMENT PLOT

    ggsave(
        filename = "figures/TCGA_COAD_Hallmark_GSEA.png",
        plot = pathway_plot,
        width = 12,
        height = 8,
        dpi = 300
    )

} else {

    message(
        "No pathways met the adjusted p-value < 0.05 threshold."
    )

}


# 13. COMPLETION MESSAGE

cat("Pathway enrichment analysis completed.\n")
