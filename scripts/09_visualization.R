library(DESeq2)
library(ggplot2)
library(pheatmap)

dir.create("figures", showWarnings = FALSE)

# Import differential expression results
res <- read.csv(
    "results/deseq2/differential_expression.csv"
)

dds <- readRDS("results/deseq2/dds_fitted.rds")
vsd <- readRDS("results/deseq2/vsd.rds")

# Classify genes
res$status <- "Not significant"

res$status[
    !is.na(res$padj) &
    res$padj < 0.05 &
    res$log2FoldChange >= 1
] <- "Upregulated"

res$status[
    !is.na(res$padj) &
    res$padj < 0.05 &
    res$log2FoldChange <= -1
] <- "Downregulated"

res$status[
    !is.na(res$padj) &
    res$padj < 0.05 &
    abs(res$log2FoldChange) < 1
] <- "Significant <2-fold"

colors <- c(
    "Upregulated" = "#D73027",
    "Downregulated" = "#4575B4",
    "Significant <2-fold" = "#B0B0B0",
    "Not significant" = "#D9D9D9"
)

# Volcano plot
# Cap -log10 adjusted p-values at 50
# to accommodate numerical underflow
res$negLogP <- pmin(
    -log10(pmax(res$padj, 1e-50)), 50
)

volcano <- ggplot(
    res,
    aes(x = log2FoldChange,
        y = negLogP,
        color = status)
) +
    geom_point(size = 1.5, alpha = 0.7) +
    scale_color_manual(values = colors) +
    geom_vline(
        xintercept = c(-1, 1),
        linetype = "dashed"
    ) +
    geom_hline(
        yintercept = -log10(0.05),
        linetype = "dashed"
    ) +
    theme_bw() +
    labs(
        title = "Transcriptional response to ethanol stress",
        x = "Log2 fold change",
        y = "-Log10 adjusted p-value (capped at 50)",
        color = "Expression"
    )

ggsave(
    "figures/volcano_plot.png",
    volcano,
    width = 8, height = 6, dpi = 300
)

# MA plot
ma <- ggplot(
    res,
    aes(x = baseMean,
        y = log2FoldChange,
        color = status)
) +
    geom_point(size = 1.5, alpha = 0.7) +
    scale_x_log10() +
    scale_color_manual(values = colors) +
    geom_hline(
        yintercept = c(-1, 0, 1),
        linetype = "dashed"
    ) +
    theme_bw() +
    labs(
        title = "MA plot of ethanol stress response",
        x = "Mean normalized expression",
        y = "Log2 fold change",
        color = "Expression"
    )

ggsave(
    "figures/MA_plot.png",
    ma,
    width = 8, height = 6, dpi = 300
)

# Sample annotations
annotation <- data.frame(
    Condition = colData(vsd)$condition,
    row.names = colnames(vsd)
)

# Select top 50 significant genes
# Rank by absolute Wald statistic
sig <- subset(res, !is.na(padj) & padj < 0.05)

sig <- sig[order(abs(sig$stat),
                 decreasing = TRUE), ]

top_genes <- head(sig$gene_id, 50)

mat <- assay(vsd)[top_genes, , drop = FALSE]

# Gene expression heatmap
pheatmap(
    mat,
    scale = "row",
    annotation_col = annotation,
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    fontsize_row = 7,
    main = "Top 50 differentially expressed genes",
    filename = "figures/expression_heatmap.png",
    width = 7,
    height = 10
)

# Sample correlation heatmap
cor_mat <- cor(assay(vsd))

pheatmap(
    cor_mat,
    annotation_col = annotation,
    display_numbers = TRUE,
    number_format = "%.3f",
    main = "Sample Pearson correlations",
    filename = "figures/sample_correlation.png",
    width = 7,
    height = 6
)

cat("All visualization figures generated.\n")
