library(DESeq2)
library(ggplot2)

dir.create("results/deseq2", recursive = TRUE,
           showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

# Import featureCounts output
fc <- read.delim(
    "results/counts/gene_counts.txt",
    skip = 1,
    check.names = FALSE
)

counts <- as.matrix(fc[, 7:ncol(fc)])
rownames(counts) <- fc$Geneid
colnames(counts) <- basename(dirname(colnames(counts)))

# Import sample metadata
metadata <- read.csv(
    "metadata/samples.csv",
    row.names = 1
)

metadata <- metadata[colnames(counts), , drop = FALSE]
metadata$condition <- factor(
    metadata$condition,
    levels = c("control", "ethanol")
)

stopifnot(identical(colnames(counts), rownames(metadata)))

# Construct DESeq2 dataset
dds <- DESeqDataSetFromMatrix(
    countData = counts,
    colData = metadata,
    design = ~ condition
)

# Filter low-expression genes
keep <- rowSums(counts(dds) >= 10) >= 3
dds <- dds[keep, ]

# Estimate normalization size factors
dds <- estimateSizeFactors(dds)

# Export count matrices
write.csv(counts, "results/deseq2/raw_counts.csv")

write.csv(
    counts(dds, normalized = TRUE),
    "results/deseq2/normalized_counts.csv"
)

# Variance-stabilizing transformation
vsd <- varianceStabilizingTransformation(
    dds, blind = TRUE
)

# Generate PCA plot
p <- plotPCA(vsd, intgroup = "condition") +
    theme_bw() +
    ggtitle("PCA of yeast RNA-seq samples")

ggsave("figures/PCA.png", p,
       width = 7, height = 5, dpi = 300)

# Export sample correlations
write.csv(
    cor(assay(vsd)),
    "results/deseq2/sample_correlations.csv"
)

# Save R objects
saveRDS(dds, "results/deseq2/dds.rds")
saveRDS(vsd, "results/deseq2/vsd.rds")

# Print summary
cat("Original genes:", nrow(counts), "\n")
cat("Retained genes:", nrow(dds), "\n")
cat("Removed genes:", sum(!keep), "\n")

print(sizeFactors(dds))
print(plotPCA(vsd, intgroup = "condition",
              returnData = TRUE))
