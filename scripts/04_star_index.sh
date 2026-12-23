#!/usr/bin/env bash

set -euo pipefail

cd "$(dirname "$0")/.."

mkdir -p data/reference/star_index

STAR \
    --runThreadN 4 \
    --runMode genomeGenerate \
    --genomeDir data/reference/star_index \
    --genomeFastaFiles data/reference/Saccharomyces_cerevisiae.R64-1-1.dna.toplevel.fa \
    --sjdbGTFfile data/reference/Saccharomyces_cerevisiae.R64-1-1.60.gtf \
    --sjdbOverhang 49 \
    --genomeSAindexNbases 10

echo "STAR genome indexing complete."
