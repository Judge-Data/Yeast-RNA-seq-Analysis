#!/usr/bin/env bash

set -euo pipefail

cd "$(dirname "$0")/.."

mkdir -p data/raw data/sra data/tmp

tail -n +2 metadata/samples.csv |
while IFS=, read -r sample geo sra strain condition replicate layout
do
    if [ -s "data/raw/$sample.fastq.gz" ] &&
       gzip -t "data/raw/$sample.fastq.gz" 2>/dev/null; then
        echo "Skipping $sample: valid FASTQ archive already exists."
        continue
    fi

    echo "Downloading $sample ($sra)"

    prefetch "$sra" --output-directory data/sra

    fasterq-dump "data/sra/$sra/$sra.sra" \
        --outdir data/raw \
        --temp data/tmp \
        --threads 4 \
        --force

    gzip -c "data/raw/$sra.fastq" \
        > "data/raw/$sample.fastq.gz.tmp"

    gzip -t "data/raw/$sample.fastq.gz.tmp"

    mv "data/raw/$sample.fastq.gz.tmp" \
       "data/raw/$sample.fastq.gz"

    rm "data/raw/$sra.fastq"

    echo "Completed $sample"
done

echo "All downloads completed."
