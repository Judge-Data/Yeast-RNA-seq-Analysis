library(DESeq2)
library(ggplot2)
library(ggrepel)
library(pheatmap)
library(scales)

dir.create("figures", showWarnings = FALSE)

# ==================================================
# 1. Import existing analysis results
# ==================================================

res <- read.csv(
    "results/deseq2/differential_expression.csv"
)

annotated <- read.csv(
    "results/deseq2/annotated_DE_results.csv"
)

vsd <- readRDS("results/deseq2/vsd.rds")

targeted <- read.csv(
    "results/targeted/targeted_gene_results.csv"
)

# ==================================================
# 2. Global visualization settings
# ==================================================

blue <- "#4575B4"
red <- "#D73027"

condition_colors <- c(
    control = blue,
    ethanol = red
)

expression_colors <- c(
    "Downregulated" = blue,
    "Not significant" = "#D9D9D9",
    "Significant <2-fold" = "#999999",
    "Upregulated" = red
)

annotation_colors <- list(
    Condition = condition_colors
)

publication_theme <- theme_bw(base_size = 13) +
    theme(
        plot.title = element_text(
            size = 17,
            face = "bold",
            margin = margin(b = 12)
        ),
        axis.title = element_text(
            size = 14,
            face = "bold"
        ),
        axis.text = element_text(
            size = 12,
            color = "black"
        ),
        legend.title = element_text(
            size = 12,
            face = "bold"
        ),
        legend.text = element_text(size = 11),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(
            color = "grey92"
        ),
        plot.margin = margin(15, 20, 15, 15)
    )

save_plot <- function(plot, filename, width, height) {
    ggsave(
        filename = file.path("figures", filename),
        plot = plot,
        width = width,
        height = height,
        units = "in",
        dpi = 300,
        bg = "white"
    )
}

# ==================================================
# 3. PCA plot
# ==================================================

pca_data <- plotPCA(
    vsd,
    intgroup = "condition",
    returnData = TRUE
)

percent_var <- round(
    100 * attr(pca_data, "percentVar")
)

pca <- ggplot(
    pca_data,
    aes(PC1, PC2, color = condition)
) +
    geom_point(size = 4) +
    geom_text_repel(
        aes(label = name),
        size = 4.5,
        box.padding = 0.7,
        point.padding = 0.5,
        force = 3,
        max.overlaps = Inf,
        max.iter = 10000,
        min.segment.length = 0,
        segment.color = "grey50",
        show.legend = FALSE,
        seed = 42
    ) +
    scale_color_manual(values = condition_colors) +
    scale_x_continuous(
        expand = expansion(mult = 0.18)
    ) +
    scale_y_continuous(
        expand = expansion(mult = 0.18)
    ) +
    labs(
        title = "PCA of yeast RNA-seq samples",
        x = paste0(
            "PC1 (", percent_var[1], "% variance)"
        ),
        y = paste0(
            "PC2 (", percent_var[2], "% variance)"
        ),
        color = "Condition"
    ) +
    publication_theme

save_plot(pca, "PCA.png", 9, 6.5)

# ==================================================
# 4. Differential expression classification
# ==================================================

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

res$status <- factor(
    res$status,
    levels = c(
        "Not significant",
        "Significant <2-fold",
        "Downregulated",
        "Upregulated"
    )
)

# Plot gray points first and significant
# colored points on top.

res <- res[order(res$status), ]

# ==================================================
# 5. Volcano plot
# ==================================================

res$negLogP <- pmin(
    -log10(pmax(res$padj, 1e-50)),
    50
)

volcano <- ggplot(
    res,
    aes(
        x = log2FoldChange,
        y = negLogP,
        color = status
    )
) +
    geom_vline(
        xintercept = c(-1, 1),
        linetype = "dashed",
        linewidth = 0.5
    ) +
    geom_hline(
        yintercept = -log10(0.05),
        linetype = "dashed",
        linewidth = 0.5
    ) +
    geom_point(
        size = 1.6,
        alpha = 0.7,
        na.rm = TRUE
    ) +
    scale_color_manual(
        values = expression_colors
    ) +
    labs(
        title = "Transcriptional response to ethanol stress",
        x = expression(log[2]~"fold change"),
        y = expression(-log[10]~"adjusted p-value"),
        color = "Expression",
        caption = paste(
            "Thresholds: adjusted p-value < 0.05;",
            "|log2 fold change| >= 1.",
            "\nY-axis values capped at 50."
        )
    ) +
    publication_theme +
    theme(
        legend.position = "bottom",
        plot.caption = element_text(
            size = 10,
            hjust = 0
        )
    ) +
    guides(
        color = guide_legend(
            nrow = 2,
            byrow = TRUE,
            override.aes = list(
                size = 3,
                alpha = 1
            )
        )
    )

save_plot(volcano, "volcano_plot.png", 9, 7)

# ==================================================
# 6. MA plot
# ==================================================

ma <- ggplot(
    subset(res, baseMean > 0),
    aes(
        x = baseMean,
        y = log2FoldChange,
        color = status
    )
) +
    geom_hline(
        yintercept = 0,
        linewidth = 0.5
    ) +
    geom_hline(
        yintercept = c(-1, 1),
        linetype = "dashed",
        linewidth = 0.5
    ) +
    geom_point(
        size = 1.6,
        alpha = 0.7,
        na.rm = TRUE
    ) +
    scale_x_log10(
        labels = scales::label_comma()
    ) +
    scale_color_manual(
        values = expression_colors
    ) +
    labs(
        title = "MA plot of ethanol stress response",
        x = "Mean normalized expression",
        y = expression(log[2]~"fold change"),
        color = "Expression"
    ) +
    publication_theme +
    theme(legend.position = "bottom") +
    guides(
        color = guide_legend(
            nrow = 2,
            byrow = TRUE,
            override.aes = list(
                size = 3,
                alpha = 1
            )
        )
    )

save_plot(ma, "MA_plot.png", 9, 7)

# ==================================================
# 7. Heatmap sample annotations
# ==================================================

annotation <- data.frame(
    Condition = colData(vsd)$condition,
    row.names = colnames(vsd)
)

heatmap_colors <- colorRampPalette(
    c(blue, "#FFFFFF", red)
)(100)

# ==================================================
# 8. Top 50 gene expression heatmap
# ==================================================

sig <- subset(
    res,
    !is.na(padj) & padj < 0.05
)

sig <- sig[
    order(
        -abs(sig$stat),
        sig$gene_id
    ),
]

top_genes <- head(sig$gene_id, 50)

mat <- assay(vsd)[top_genes, , drop = FALSE]

gene_labels <- annotated$gene_name[
    match(top_genes, annotated$gene_id)
]

missing_names <- is.na(gene_labels) |
    gene_labels == ""

gene_labels[missing_names] <-
    top_genes[missing_names]

# Preserve unique labels if gene names are duplicated.

duplicate_names <- duplicated(gene_labels) |
    duplicated(gene_labels, fromLast = TRUE)

gene_labels[duplicate_names] <- paste0(
    gene_labels[duplicate_names],
    " (",
    top_genes[duplicate_names],
    ")"
)

pheatmap(
    mat,
    scale = "row",
    color = heatmap_colors,
    annotation_col = annotation,
    annotation_colors = annotation_colors,
    labels_row = gene_labels,
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    fontsize = 12,
    fontsize_row = 11,
    fontsize_col = 11,
    angle_col = "45",
    border_color = NA,
    main = "Top 50 differentially expressed genes",
    filename = "figures/expression_heatmap.png",
    width = 9,
    height = 14
)

# ==================================================
# 9. Sample correlation heatmap
# ==================================================

cor_mat <- cor(assay(vsd))

cor_colors <- colorRampPalette(
    c("#DCE9F5", "#7EA6D2", "#24568C")
)(100)

# Improve numerical contrast against cell colors.

cor_labels <- matrix(
    sprintf("%.3f", cor_mat),
    nrow = nrow(cor_mat),
    dimnames = dimnames(cor_mat)
)

pheatmap(
    cor_mat,
    color = cor_colors,
    breaks = seq(
        min(cor_mat),
        1,
        length.out = 101
    ),
    annotation_col = annotation,
    annotation_colors = annotation_colors,
    display_numbers = cor_labels,
    number_color = "black",
    fontsize_number = 12,
    fontsize = 12,
    fontsize_row = 11,
    fontsize_col = 11,
    angle_col = "45",
    border_color = "white",
    main = "Sample Pearson correlations",
    filename = "figures/sample_correlation.png",
    width = 9,
    height = 7
)

# ==================================================
# 10. GO enrichment figures
# ==================================================

# Use existing enrichment results.
# No enrichment statistics are recalculated.

plot_go <- function(direction) {

    tab <- read.csv(
        paste0(
            "results/enrichment/GO_",
            direction,
            "_significant.csv"
        )
    )

    tab <- tab[
        order(tab$p.adjust, tab$ID),
    ]

    tab <- head(tab, 15)

    if (nrow(tab) == 0) {
        return(invisible(NULL))
    }

    # Convert GeneRatio fractions to numeric values.

    tab$Ratio <- vapply(
        strsplit(
            as.character(tab$GeneRatio),
            "/",
            fixed = TRUE
        ),
        function(x) {
            as.numeric(x[1]) / as.numeric(x[2])
        },
        numeric(1)
    )

    # Wrap long descriptions without removing text.

    tab$Label <- vapply(
        tab$Description,
        function(x) {
            paste(
                strwrap(x, width = 45),
                collapse = "\n"
            )
        },
        character(1)
    )

    tab$Label <- make.unique(tab$Label)

    tab$Label <- factor(
        tab$Label,
        levels = rev(tab$Label)
    )

    # Log-transform significance for color mapping.

    tab$Significance <- -log10(
        pmax(
            tab$p.adjust,
            .Machine$double.xmin
        )
    )

    p <- ggplot(
        tab,
        aes(
            x = Ratio,
            y = Label,
            size = Count,
            color = Significance
        )
    ) +
        geom_point(alpha = 0.9) +
        scale_color_gradient(
            low = blue,
            high = red
        ) +
        scale_size_continuous(
            range = c(3, 10)
        ) +
        scale_x_continuous(
            labels = scales::label_percent(
                accuracy = 1
            ),
            expand = expansion(mult = c(0.05, 0.12))
        ) +
        labs(
            title = paste(
                "GO enrichment:",
                direction,
                "genes"
            ),
            x = "Gene ratio",
            y = NULL,
            color = expression(
                -log[10]~"adjusted p-value"
            ),
            size = "Gene count"
        ) +
        publication_theme +
        theme(
            axis.text.y = element_text(
                size = 11,
                lineheight = 1.05
            ),
            panel.grid.major.y = element_line(
                color = "grey93"
            ),
            legend.position = "right"
        )

    # Automatically increase figure height
    # according to the number of wrapped lines.

    line_counts <- lengths(
        strsplit(
            as.character(tab$Label),
            "\n",
            fixed = TRUE
        )
    )

    plot_height <- max(
        10,
        2 + 0.38 * nrow(tab) +
            0.25 * sum(line_counts)
    )

    save_plot(
        p,
        paste0("GO_", direction, ".png"),
        width = 13,
        height = plot_height
    )
}

plot_go("upregulated")
plot_go("downregulated")

# ==================================================
# 11. Targeted gene population analysis
# ==================================================

targeted$population <- factor(
    targeted$population,
    levels = c(
        "Cytoplasmic LSU",
        "Cytoplasmic SSU",
        "Mitochondrial LSU",
        "Mitochondrial SSU",
        "Ribosome biogenesis",
        "Protein refolding",
        "Trehalose metabolism"
    )
)

targeted$status <- factor(
    targeted$status,
    levels = c(
        "Other",
        "Downregulated",
        "Upregulated"
    )
)

targeted <- targeted[
    order(targeted$status),
]

targeted_plot <- ggplot(
    targeted,
    aes(
        x = population,
        y = log2FoldChange
    )
) +
    geom_boxplot(
        outlier.shape = NA,
        fill = "grey93",
        width = 0.5,
        linewidth = 0.6
    ) +
    geom_hline(
        yintercept = 0,
        linewidth = 0.5
    ) +
    geom_hline(
        yintercept = c(-1, 1),
        linetype = "dashed",
        linewidth = 0.5
    ) +
    geom_point(
        aes(color = status),
        position = position_jitter(
            width = 0.17,
            height = 0,
            seed = 42
        ),
        size = 1.8,
        alpha = 0.7
    ) +
    scale_color_manual(
        values = c(
            "Downregulated" = blue,
            "Upregulated" = red,
            "Other" = "#999999"
        )
    ) +
    coord_flip() +
    labs(
        title = "Targeted analysis of ethanol stress response",
        x = NULL,
        y = expression(log[2]~"fold change"),
        color = "Expression"
    ) +
    publication_theme +
    theme(
        legend.position = "bottom",
        axis.text.y = element_text(size = 12)
    ) +
    guides(
        color = guide_legend(
            override.aes = list(
                size = 3,
                alpha = 1
            )
        )
    )

save_plot(
    targeted_plot,
    "targeted_gene_populations.png",
    11,
    8
)

cat("\nAll eight final figures generated.\n")
