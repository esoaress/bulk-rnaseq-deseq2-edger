library(edgeR)
library(limma)
library(ggplot2)

# Import counts and metadata
counts <- readRDS("data/counts.rds")
metadata <- readRDS("data/metadata.rds")

stopifnot(identical(colnames(counts), rownames(metadata)))

# Define experimental factors
metadata$cell <- factor(metadata$cell)
metadata$dex <- relevel(factor(metadata$dex), ref = "untrt")

# Paired experimental design
design <- model.matrix(~ cell + dex, data = metadata)

# Create DGEList
y <- DGEList(counts = counts)

# Consistent filtering across methods
keep <- rowSums(y$counts >= 10) >= 4
y <- y[keep, , keep.lib.sizes = FALSE]

# TMM normalization
y <- calcNormFactors(y, method = "TMM")

dir.create("figures", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

# Estimate mean-variance relationship
pdf("figures/limma_voom_mean_variance.pdf",
    width = 7, height = 5)

v <- voom(y, design, plot = TRUE)

dev.off()

# Fit linear model
fit <- lmFit(v, design)

# Empirical Bayes moderation
fit <- eBayes(fit)

# Differential expression results
res <- topTable(
    fit,
    coef = "dextrt",
    number = Inf,
    adjust.method = "BH"
)

print(summary(decideTests(fit[, "dextrt"])))

# Export results
write.csv(res, "results/limma_voom_results.csv")
write.csv(v$E, "results/limma_voom_logCPM.csv")

saveRDS(fit, "results/limma_voom_fit.rds")

# MA plot
pdf("figures/limma_voom_MA.pdf",
    width = 7, height = 5)

plotMD(fit, column = "dextrt")
abline(h = 0, lty = 2)

dev.off()

cat("Limma-voom analysis completed successfully\n")
