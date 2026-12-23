#!/usr/bin/env bash

set -euo pipefail

cd "$(dirname "$0")/.."

mkdir -p results/fastqc results/multiqc

fastqc data/raw/*.fastq.gz \
    --threads 4 \
    --outdir results/fastqc

multiqc results/fastqc \
    --outdir results/multiqc

echo "Quality control complete."
