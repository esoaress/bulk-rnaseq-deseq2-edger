library(airway)
library(SummarizedExperiment)

data(airway)

# Extract raw counts and sample metadata
counts <- assay(airway)
metadata <- as.data.frame(colData(airway))

# Verify sample correspondence
stopifnot(
    identical(colnames(counts), rownames(metadata))
)

# Inspect the dataset
cat("Number of genes:", nrow(counts), "\n")
cat("Number of samples:", ncol(counts), "\n")

print(metadata)
print(table(metadata$dex))
print(table(metadata$cell))

# Save input files
dir.create("data", showWarnings = FALSE)

saveRDS(counts, "data/counts.rds")
saveRDS(metadata, "data/metadata.rds")

write.csv(metadata, "data/metadata.csv")

write.csv(
    counts,
    "data/raw_counts.csv"
)

cat("Data successfully exported\n")
