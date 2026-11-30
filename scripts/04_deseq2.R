library(DESeq2)
library(ggplot2)

# Load data
counts <- readRDS("data/counts.rds")
metadata <- readRDS("data/metadata.rds")

# Verify sample correspondence
stopifnot(identical(colnames(counts), rownames(metadata)))

# Define experimental factors
metadata$cell <- factor(metadata$cell)
metadata$dex <- relevel(factor(metadata$dex), ref = "untrt")

# Create DESeq2 object
dds <- DESeqDataSetFromMatrix(
    countData = counts,
    colData = metadata,
    design = ~ cell + dex
)

# Filter lowly expressed genes
keep <- rowSums(counts(dds) >= 10) >= 4
dds <- dds[keep, ]

# Normalization and differential expression
dds <- DESeq(dds)

# Extract treatment effect
res <- results(
    dds,
    contrast = c("dex", "trt", "untrt"),
    alpha = 0.05
)

summary(res)

# Export results
dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

res_df <- as.data.frame(res)
res_df <- res_df[order(res_df$padj), ]

write.csv(res_df, "results/DESeq2_results.csv")
saveRDS(dds, "results/DESeq2_object.rds")

# Variance-stabilizing transformation
vsd <- vst(dds, blind = FALSE)

# PCA
p <- plotPCA(vsd, intgroup = c("dex", "cell")) +
    theme_bw() +
    ggtitle("PCA of airway RNA-seq samples")

ggsave("figures/DESeq2_PCA.pdf", p,
       width = 7, height = 5)

# MA plot
pdf("figures/DESeq2_MA_plot.pdf", width = 7, height = 5)
plotMA(res, ylim = c(-5, 5))
dev.off()

# Normalized counts
write.csv(
    counts(dds, normalized = TRUE),
    "results/DESeq2_normalized_counts.csv"
)

# Record software versions
writeLines(
    capture.output(sessionInfo()),
    "results/sessionInfo.txt"
)

cat("DESeq2 analysis completed successfully\n")
