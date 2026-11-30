library(edgeR)
library(ggplot2)

# Import data
counts <- readRDS("data/counts.rds")
metadata <- readRDS("data/metadata.rds")

stopifnot(identical(colnames(counts), rownames(metadata)))

metadata$cell <- factor(metadata$cell)
metadata$dex <- relevel(factor(metadata$dex), ref = "untrt")

# Paired experimental design
design <- model.matrix(~ cell + dex, data = metadata)

# Create edgeR object
y <- DGEList(counts = counts)

# Use the same initial filtering as DESeq2
keep <- rowSums(y$counts >= 10) >= 4
y <- y[keep, , keep.lib.sizes = FALSE]

# TMM normalization
y <- calcNormFactors(y, method = "TMM")

# Estimate dispersion
y <- estimateDisp(y, design)

# Fit quasi-likelihood model
fit <- glmQLFit(y, design, robust = TRUE)

# Test dexamethasone treatment effect
qlf <- glmQLFTest(fit, coef = "dextrt")

# Extract results
res <- topTags(qlf, n = Inf)$table

print(summary(decideTests(qlf)))

# Export results
dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

write.csv(res, "results/edgeR_results.csv")
saveRDS(y, "results/edgeR_object.rds")

# Export normalized log2 CPM
logCPM <- cpm(y, log = TRUE, prior.count = 2)

write.csv(logCPM, "results/edgeR_logCPM.csv")

# MDS plot
pdf("figures/edgeR_MDS.pdf", width = 7, height = 5)
plotMDS(y, labels = metadata$dex,
        col = as.integer(metadata$dex))
dev.off()

# MA plot
pdf("figures/edgeR_MA_plot.pdf", width = 7, height = 5)
plotMD(qlf, status = decideTests(qlf))
abline(h = 0, lty = 2)
dev.off()

cat("edgeR analysis completed successfully\n")
