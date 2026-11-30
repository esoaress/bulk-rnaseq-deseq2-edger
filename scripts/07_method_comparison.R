library(ggplot2)
library(pheatmap)

# Import differential expression results
deseq <- read.csv(
    "results/DESeq2_results.csv",
    row.names = 1
)

edger <- read.csv(
    "results/edgeR_results.csv",
    row.names = 1
)

limma <- read.csv(
    "results/limma_voom_results.csv",
    row.names = 1
)

# Identify common genes
genes <- Reduce(
    intersect,
    list(rownames(deseq),
         rownames(edger),
         rownames(limma))
)

# Combine results
comparison <- data.frame(
    gene = genes,
    DESeq2_logFC = deseq[genes, "log2FoldChange"],
    edgeR_logFC = edger[genes, "logFC"],
    limma_logFC = limma[genes, "logFC"],
    DESeq2_FDR = deseq[genes, "padj"],
    edgeR_FDR = edger[genes, "FDR"],
    limma_FDR = limma[genes, "adj.P.Val"]
)

# Fold-change correlation
fc <- comparison[, 2:4]

cor_matrix <- cor(
    fc,
    method = "spearman",
    use = "complete.obs"
)

print(cor_matrix)

pheatmap(
    cor_matrix,
    display_numbers = TRUE,
    number_format = "%.3f",
    main = "Log2 fold-change concordance",
    filename = "figures/method_correlation.pdf"
)

# Significant genes
sig <- data.frame(
    DESeq2 = comparison$DESeq2_FDR < 0.05,
    edgeR = comparison$edgeR_FDR < 0.05,
    limma = comparison$limma_FDR < 0.05
)

sig[is.na(sig)] <- FALSE

print(colSums(sig))

# Genes significant in all three methods
comparison$consensus <- rowSums(sig) == 3

cat(
    "Consensus significant genes:",
    sum(comparison$consensus),
    "\n"
)

# Fold-change scatterplot
p <- ggplot(
    comparison,
    aes(DESeq2_logFC, edgeR_logFC)
) +
    geom_point(
        aes(color = consensus),
        alpha = 0.5,
        size = 0.8
    ) +
    geom_abline(
        slope = 1,
        intercept = 0,
        linetype = "dashed"
    ) +
    scale_color_manual(
        values = c("grey70", "firebrick")
    ) +
    theme_bw() +
    labs(
        x = "DESeq2 log2 fold change",
        y = "edgeR log2 fold change",
        title = "Differential expression concordance"
    )

ggsave(
    "figures/DESeq2_vs_edgeR.pdf",
    p, width = 6, height = 6
)

# Export comparison
write.csv(
    comparison,
    "results/method_comparison.csv",
    row.names = FALSE
)

write.csv(
    comparison[comparison$consensus, ],
    "results/consensus_DEGs.csv",
    row.names = FALSE
)

cat("Method comparison completed successfully\n")
