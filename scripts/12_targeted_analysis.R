library(ggplot2)
library(AnnotationDbi)
library(org.Sc.sgd.db)

dir.create("results/targeted",
           recursive = TRUE,
           showWarnings = FALSE)

dir.create("figures", showWarnings = FALSE)

# Import annotated differential expression results
res <- read.csv(
    "results/deseq2/annotated_DE_results.csv"
)

# Retrieve genes associated with a GO term
get_go_genes <- function(go_id) {

    mapping <- AnnotationDbi::select(
        org.Sc.sgd.db,
        keys = go_id,
        keytype = "GOALL",
        columns = "ORF"
    )

    unique(na.omit(mapping$ORF))
}

# Define gene populations
groups <- list(

    "Cytoplasmic LSU" = res$gene_id[
        grepl("^RPL[0-9]", res$gene_name)
    ],

    "Cytoplasmic SSU" = res$gene_id[
        grepl("^RPS[0-9]", res$gene_name)
    ],

    "Mitochondrial LSU" = res$gene_id[
        grepl("^MRPL[0-9]", res$gene_name)
    ],

    "Mitochondrial SSU" = res$gene_id[
        grepl("^MRPS[0-9]", res$gene_name)
    ],

    "Ribosome biogenesis" =
        get_go_genes("GO:0042254"),

    "Protein refolding" =
        get_go_genes("GO:0042026"),

    "Trehalose metabolism" =
        get_go_genes("GO:0005991")
)

# Extract differential expression results
targeted <- do.call(
    rbind,
    lapply(names(groups), function(group) {

        tab <- res[
            res$gene_id %in% groups[[group]] &
            !is.na(res$padj), 
        ]

        tab$population <- group
        tab
    })
)

# Classify differential expression
targeted$status <- "Other"

targeted$status[
    targeted$padj < 0.05 &
    targeted$log2FoldChange >= 1
] <- "Upregulated"

targeted$status[
    targeted$padj < 0.05 &
    targeted$log2FoldChange <= -1
] <- "Downregulated"

targeted$population <- factor(
    targeted$population,
    levels = names(groups)
)

# Calculate population-level statistics
summary_table <- do.call(
    rbind,
    lapply(names(groups), function(group) {

        tab <- targeted[
            targeted$population == group,
        ]

        n <- nrow(tab)

        data.frame(
            Population = group,
            Total_genes = n,
            Mean_log2FC = mean(tab$log2FoldChange),
            Median_log2FC = median(tab$log2FoldChange),
            SD_log2FC = sd(tab$log2FoldChange),
            Significant = sum(tab$padj < 0.05),
            Upregulated = sum(
                tab$status == "Upregulated"
            ),
            Downregulated = sum(
                tab$status == "Downregulated"
            ),
            Percent_up = 100 * sum(
                tab$status == "Upregulated"
            ) / n,
            Percent_down = 100 * sum(
                tab$status == "Downregulated"
            ) / n
        )
    })
)

# Export results
write.csv(
    targeted,
    "results/targeted/targeted_gene_results.csv",
    row.names = FALSE
)

write.csv(
    summary_table,
    "results/targeted/population_summary.csv",
    row.names = FALSE
)

# Generate fold-change distribution plot
p <- ggplot(
    targeted,
    aes(
        x = population,
        y = log2FoldChange
    )
) +
    geom_boxplot(
        outlier.shape = NA,
        fill = "grey90"
    ) +
    geom_jitter(
        aes(color = status),
        width = 0.18,
        height = 0,
        size = 1.6,
        alpha = 0.65
    ) +
    scale_color_manual(
        values = c(
            "Upregulated" = "#D73027",
            "Downregulated" = "#4575B4",
            "Other" = "#999999"
        )
    ) +
    geom_hline(
        yintercept = 0,
        linetype = "solid"
    ) +
    geom_hline(
        yintercept = c(-1, 1),
        linetype = "dashed"
    ) +
    coord_flip() +
    theme_bw() +
    labs(
        title = "Targeted analysis of ethanol stress response",
        x = NULL,
        y = "Log2 fold change",
        color = "Expression"
    )

ggsave(
    "figures/targeted_gene_populations.png",
    p,
    width = 10,
    height = 7,
    dpi = 300
)

print(
    summary_table,
    row.names = FALSE,
    digits = 4
)

cat("\nTargeted gene analysis complete.\n")
