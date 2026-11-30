library(clusterProfiler)
library(org.Hs.eg.db)
library(ReactomePA)
library(enrichplot)
library(ggplot2)

# Import differential expression results
res <- read.csv(
    "results/DESeq2_results.csv",
    row.names = 1
)

res$ENSEMBL <- sub("\\..*$", "", rownames(res))

# Define genes eligible for significance testing
tested <- res[!is.na(res$padj), ]

# Convert Ensembl IDs to Entrez IDs
mapping <- bitr(
    unique(res$ENSEMBL),
    fromType = "ENSEMBL",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db
)

annotated <- merge(res, mapping, by = "ENSEMBL")

# Background universe
universe <- unique(
    annotated$ENTREZID[!is.na(annotated$padj)]
)

# Upregulated and downregulated genes
up <- unique(subset(
    annotated,
    padj < 0.05 & log2FoldChange > 1
)$ENTREZID)

down <- unique(subset(
    annotated,
    padj < 0.05 & log2FoldChange < -1
)$ENTREZID)

cat("Upregulated genes:", length(up), "\n")
cat("Downregulated genes:", length(down), "\n")

# Helper function to export results and plots
save_enrichment <- function(x, name) {

    if (is.null(x)) return(invisible(NULL))

    tab <- as.data.frame(x)

    write.csv(
        tab,
        paste0("results/", name, ".csv"),
        row.names = FALSE
    )

    if (nrow(tab) > 0) {

        p <- dotplot(x, showCategory = 15) +
            ggtitle(name) +
            theme_bw()

        ggsave(
            paste0("figures/", name, ".pdf"),
            p, width = 10, height = 7
        )
    }
}

# Gene Ontology Biological Process
for (direction in c("up", "down")) {

    genes <- if (direction == "up") up else down

    if (length(genes) == 0) next

    go <- enrichGO(
        gene = genes,
        universe = universe,
        OrgDb = org.Hs.eg.db,
        keyType = "ENTREZID",
        ont = "BP",
        pAdjustMethod = "BH",
        pvalueCutoff = 0.05,
        readable = TRUE
    )

    save_enrichment(
        go, paste0("GO_BP_", direction)
    )

    # Reactome pathway enrichment
    reactome <- enrichPathway(
        gene = genes,
        universe = universe,
        organism = "human",
        pAdjustMethod = "BH",
        pvalueCutoff = 0.05,
        readable = TRUE
    )

    save_enrichment(
        reactome, paste0("Reactome_", direction)
    )
}

# GSEA using DESeq2 Wald statistics
ranked <- annotated[is.finite(annotated$stat), ]

# Retain one entry per Entrez gene
ranked <- ranked[
    order(abs(ranked$stat), decreasing = TRUE),
]

ranked <- ranked[!duplicated(ranked$ENTREZID), ]

gene_list <- ranked$stat
names(gene_list) <- ranked$ENTREZID

gene_list <- sort(gene_list, decreasing = TRUE)

set.seed(42)

gsea <- gseGO(
    geneList = gene_list,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",
    minGSSize = 10,
    maxGSSize = 500,
    pvalueCutoff = 0.05,
    verbose = FALSE
)

save_enrichment(gsea, "GSEA_GO_BP")

saveRDS(gsea, "results/GSEA_GO_BP.rds")

cat("Functional enrichment completed\n")
