library(org.Sc.sgd.db)
library(AnnotationDbi)

# Import differential expression results
res <- read.csv(
    "results/deseq2/differential_expression.csv"
)

# Identify recognized systematic gene identifiers
valid_ids <- intersect(
    res$gene_id,
    AnnotationDbi::keys(
        org.Sc.sgd.db,
        keytype = "ORF"
    )
)

# Retrieve standard gene names
gene_names <- AnnotationDbi::mapIds(
    org.Sc.sgd.db,
    keys = valid_ids,
    column = "COMMON",
    keytype = "ORF",
    multiVals = "first"
)

# Retrieve functional descriptions
descriptions <- AnnotationDbi::mapIds(
    org.Sc.sgd.db,
    keys = valid_ids,
    column = "DESCRIPTION",
    keytype = "ORF",
    multiVals = "first"
)

# Add annotations to differential expression results
res$gene_name <- unname(gene_names[res$gene_id])

res$description <- unname(
    descriptions[res$gene_id]
)

# Retain systematic IDs when common names are unavailable
missing <- is.na(res$gene_name) |
           res$gene_name == ""

res$gene_name[missing] <- res$gene_id[missing]

# Calculate linear fold change
res$fold_change <- 2^res$log2FoldChange

# Reorder columns
res <- res[, c(
    "gene_id",
    "gene_name",
    "description",
    "baseMean",
    "log2FoldChange",
    "fold_change",
    "lfcSE",
    "stat",
    "pvalue",
    "padj"
)]

# Export annotated results
write.csv(
    res,
    "results/deseq2/annotated_DE_results.csv",
    row.names = FALSE
)

# Print annotation summary
cat("Total genes:", nrow(res), "\n")
cat("Genes with common names:", sum(!missing), "\n")
cat("Genes retaining systematic IDs:", sum(missing), "\n")
cat("Genes with descriptions:",
    sum(!is.na(res$description)), "\n")

print(
    head(res[, c(
        "gene_id",
        "gene_name",
        "log2FoldChange",
        "fold_change",
        "padj"
    )], 15),
    row.names = FALSE
)

cat("Gene annotation complete.\n")
