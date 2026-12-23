#!/usr/bin/env bash

set -euo pipefail

cd "$(dirname "$0")/.."

mkdir -p data/reference

BASE="https://ftp.ensemblgenomes.ebi.ac.uk/pub/fungi/release-60"

FASTA="Saccharomyces_cerevisiae.R64-1-1.dna.toplevel.fa"
GTF="Saccharomyces_cerevisiae.R64-1-1.60.gtf"

download_reference() {
    local url="$1"
    local filename="$2"
    local destination="data/reference/$filename"

    if [ -s "$destination" ]; then
        echo "Skipping $filename: file already exists."
        return
    fi

    wget -O "$destination.gz.tmp" "$url"

    gzip -t "$destination.gz.tmp"

    gzip -dc "$destination.gz.tmp" > "$destination.tmp"

    mv "$destination.tmp" "$destination"

    rm "$destination.gz.tmp"
}

download_reference \
    "$BASE/fasta/saccharomyces_cerevisiae/dna/$FASTA.gz" \
    "$FASTA"

download_reference \
    "$BASE/gtf/saccharomyces_cerevisiae/$GTF.gz" \
    "$GTF"

echo "Reference download complete."
