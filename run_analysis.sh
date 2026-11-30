#!/usr/bin/env bash

set -euo pipefail

cd "$(dirname "$0")"

echo "Step 1: Import public data"
Rscript scripts/01_data_import.R

echo "Step 2: DESeq2"
Rscript scripts/04_deseq2.R

echo "Step 3: edgeR"
Rscript scripts/05_edger.R

echo "Step 4: limma-voom"
Rscript scripts/06_limma_voom.R

echo "Step 5: Statistical comparison"
Rscript scripts/07_method_comparison.R

echo "Step 6: Functional enrichment"
Rscript scripts/08_functional_enrichment.R

echo "All analyses completed successfully"
