# Comparative Bulk RNA-seq Differential Expression

## Overview

A reproducible bulk RNA-seq analysis workflow comparing
three widely used statistical frameworks:

- DESeq2
- edgeR
- limma-voom

The workflow integrates differential expression,
exploratory analysis, statistical concordance and
functional pathway enrichment.

## Public dataset

Bioconductor airway dataset:
human airway smooth muscle cells treated with
dexamethasone.

The experimental design includes four cell lines,
each measured under treated and untreated conditions.

## Statistical design

    ~ cell + dex

Cell line is included as a blocking factor to account
for the paired experimental design.

## Analytical workflow

1. Import raw counts and sample metadata
2. Filter lowly expressed genes
3. Normalize expression data
4. Perform differential expression using DESeq2
5. Perform edgeR quasi-likelihood analysis
6. Perform limma-voom analysis
7. Compare fold-change estimates and significant genes
8. Perform GO and Reactome enrichment
9. Perform gene set enrichment analysis

## Software

- R
- Bioconductor
- DESeq2
- edgeR
- limma
- clusterProfiler
- ReactomePA
- enrichplot
- org.Hs.eg.db
- ggplot2
- pheatmap

## Execution

Run from the repository root:

    bash run_analysis.sh

## Outputs

- Differential expression tables
- Normalized expression matrices
- PCA and MDS plots
- MA plots
- Fold-change correlation heatmap
- Consensus significant genes
- GO enrichment
- Reactome enrichment
- GSEA results

## Reproducibility

The same initial gene filtering, experimental design
and contrast direction are applied across the three
statistical frameworks.

All input data originate from a public dataset.

Consensus significance is used as a descriptive
assessment of agreement between methods, rather than
as an independent statistical validation.

## Dataset reference

Himes et al. (2014).
RNA-Seq transcriptome profiling identifies CRISPLD2
as a glucocorticoid responsive gene that modulates
cytokine function in airway smooth muscle cells.

DOI: 10.1371/journal.pone.0099625
