#!/usr/bin/env bash

set -euo pipefail

cd "$(dirname "$0")"

START_TIME=$(date +%s)

run_step() {
    echo
    echo "=================================================="
    echo "$1"
    echo "Started: $(date)"
    echo "=================================================="

    shift
    "$@"

    echo "Completed: $(date)"
}

echo "Yeast RNA-seq Analysis Pipeline"
echo "Pipeline started: $(date)"

run_step "Step 1: Download sequencing data" \
    bash scripts/01_download_data.sh

run_step "Step 2: Download reference genome" \
    bash scripts/02_download_reference.sh

run_step "Step 3: Sequencing quality control" \
    bash scripts/03_quality_control.sh

run_step "Step 4: STAR genome indexing" \
    bash scripts/04_star_index.sh

run_step "Step 5: STAR read alignment" \
    bash scripts/05_star_alignment.sh

run_step "Step 6: Gene quantification" \
    bash scripts/06_featurecounts.sh

run_step "Step 7: DESeq2 normalization and sample QC" \
    Rscript scripts/07_deseq2_qc.R

run_step "Step 8: Differential expression analysis" \
    Rscript scripts/08_differential_expression.R

run_step "Step 9: Differential expression visualization" \
    Rscript scripts/09_visualization.R

run_step "Step 10: Gene ontology enrichment" \
    Rscript scripts/10_go_enrichment.R

run_step "Step 11: Gene annotation" \
    Rscript scripts/11_gene_annotation.R

run_step "Step 12: Targeted gene population analysis" \
    Rscript scripts/12_targeted_analysis.R

run_step "Step 13: Final figure generation" \
    Rscript scripts/13_finalize_figures.R

END_TIME=$(date +%s)
ELAPSED=$((END_TIME - START_TIME))

echo
echo "=================================================="
echo "Pipeline completed successfully."
echo "Finished: $(date)"
echo "Total runtime: $((ELAPSED / 60)) minutes and $((ELAPSED % 60)) seconds"
echo "=================================================="
