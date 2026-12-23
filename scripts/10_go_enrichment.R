library(clusterProfiler)
library(org.Sc.sgd.db)
library(enrichplot)
library(ggplot2)

dir.create("results/enrichment",
           recursive = TRUE,
           showWarnings = FALSE)

dir.create("figures", showWarnings = FALSE)

# Import differential expression results
res <- read.csv(
    "results/deseq2/differential_expression.csv"
)

# Define background population
background <- unique(
    res$gene_id[!is.na(res$padj)]
)

# Define upregulated and downregulated populations
up <- subset(
    res,
    !is.na(padj) &
    padj < 0.05 &
    log2FoldChange >= 1
)$gene_id

down <- subset(
    res,
    !is.na(padj) &
    padj < 0.05 &
    log2FoldChange <= -1
)$gene_id

# Check annotation coverage
valid_ids <- AnnotationDbi::keys(
    org.Sc.sgd.db,
    keytype = "ORF"
)

cat("Background genes:", length(background), "\n")
cat("Recognized background IDs:",
    sum(background %in% valid_ids), "\n")
cat("Upregulated genes:", length(up), "\n")
cat("Recognized upregulated IDs:",
    sum(up %in% valid_ids), "\n")
cat("Downregulated genes:", length(down), "\n")
cat("Recognized downregulated IDs:",
    sum(down %in% valid_ids), "\n")

# Function for GO enrichment
run_go <- function(genes) {
    enrichGO(
        gene = genes,
        universe = background,
        OrgDb = org.Sc.sgd.db,
        keyType = "ORF",
        ont = "BP",
        pAdjustMethod = "BH",
        pvalueCutoff = 1,
        qvalueCutoff = 1,
        minGSSize = 10,
        maxGSSize = 500,
        readable = FALSE
    )
}

# Perform enrichment
go_up <- run_go(up)
go_down <- run_go(down)

# Export results and generate figures
export_go <- function(go, direction) {

    if (is.null(go)) {
        cat("No enrichment results:", direction, "\n")
        return(invisible(NULL))
    }

    tab <- as.data.frame(go)

    sig <- subset(
        tab,
        !is.na(p.adjust) & p.adjust < 0.05
    )

    sig <- sig[order(sig$p.adjust), ]

    write.csv(
        tab,
        paste0("results/enrichment/GO_",
               direction, "_all.csv"),
        row.names = FALSE
    )

    write.csv(
        sig,
        paste0("results/enrichment/GO_",
               direction, "_significant.csv"),
        row.names = FALSE
    )

    cat("\n", direction, "\n")
    cat("Significant GO terms:", nrow(sig), "\n")

    if (nrow(sig) > 0) {

        print(
            head(sig[, c(
                "ID",
                "Description",
                "GeneRatio",
                "BgRatio",
                "p.adjust",
                "Count"
            )], 10),
            row.names = FALSE
        )

        go_sig <- go
        go_sig@result <- sig

        p <- dotplot(
            go_sig,
            showCategory = 15,
            color = "p.adjust"
        ) +
            ggtitle(
                paste("GO enrichment:", direction)
            ) +
            theme_bw()

        ggsave(
            paste0("figures/GO_", direction, ".png"),
            p,
            width = 10,
            height = 8,
            dpi = 300
        )
    }
}

export_go(go_up, "upregulated")
export_go(go_down, "downregulated")

saveRDS(go_up,
        "results/enrichment/go_up.rds")

saveRDS(go_down,
        "results/enrichment/go_down.rds")

cat("\nGO enrichment analysis complete.\n")
