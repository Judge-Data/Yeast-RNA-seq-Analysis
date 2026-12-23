library(DESeq2)

# Load previously filtered and normalized dataset
dds <- readRDS("results/deseq2/dds.rds")

# Specify paired experimental design
dds$replicate <- factor(dds$replicate)
design(dds) <- ~ replicate + condition

# Perform differential expression analysis
dds <- DESeq(dds)

# Compare ethanol-treated samples against controls
res <- results(
    dds,
    contrast = c("condition", "ethanol", "control"),
    alpha = 0.05
)

# Convert results to dataframe
res_df <- as.data.frame(res)
res_df$gene_id <- rownames(res_df)

# Sort by adjusted p-value
res_df <- res_df[order(res_df$padj), ]

# Identify statistically significant genes
sig <- subset(
    res_df,
    !is.na(padj) & padj < 0.05
)

# Identify genes with at least twofold change
up <- subset(sig, log2FoldChange >= 1)
down <- subset(sig, log2FoldChange <= -1)

# Export results
write.csv(res_df,
          "results/deseq2/differential_expression.csv")

write.csv(sig,
          "results/deseq2/significant_genes.csv")

write.csv(up,
          "results/deseq2/upregulated_genes.csv")

write.csv(down,
          "results/deseq2/downregulated_genes.csv")

# Save fitted DESeq2 object
saveRDS(dds, "results/deseq2/dds_fitted.rds")

# Print results
summary(res)

cat("\nTotal genes analyzed:", nrow(res_df), "\n")
cat("Significant genes:", nrow(sig), "\n")
cat("Upregulated >= 2-fold:", nrow(up), "\n")
cat("Downregulated >= 2-fold:", nrow(down), "\n")
cat("Total significant >= 2-fold:",
    nrow(up) + nrow(down), "\n")

print(head(res_df, 10))
