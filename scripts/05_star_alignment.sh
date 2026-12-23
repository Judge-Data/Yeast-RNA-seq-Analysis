#!/usr/bin/env bash

set -euo pipefail

cd "$(dirname "$0")/.."

mkdir -p results/star

for file in data/raw/*.fastq.gz
do
    sample=$(basename "$file" .fastq.gz)

    echo "Aligning $sample"

    mkdir -p "results/star/$sample"

    STAR \
        --runThreadN 4 \
        --genomeDir data/reference/star_index \
        --readFilesIn "$file" \
        --readFilesCommand zcat \
        --outFileNamePrefix "results/star/$sample/" \
        --outSAMtype BAM SortedByCoordinate \
        --outSAMunmapped Within

    samtools index \
        "results/star/$sample/Aligned.sortedByCoord.out.bam"

    echo "Completed $sample"
done

echo "All alignments complete."
