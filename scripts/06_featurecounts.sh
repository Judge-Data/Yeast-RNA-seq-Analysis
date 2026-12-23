#!/usr/bin/env bash

set -euo pipefail

cd "$(dirname "$0")/.."

mkdir -p results/counts

featureCounts \
    -T 4 \
    -s 2 \
    -t exon \
    -g gene_id \
    -a data/reference/Saccharomyces_cerevisiae.R64-1-1.60.gtf \
    -o results/counts/gene_counts.txt \
    results/star/*/Aligned.sortedByCoord.out.bam

echo "Gene quantification complete."
