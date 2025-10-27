#!/bin/bash

# Download GTF annotation file for RNA-seq counting
BASE_DIR=~/pheonix/MEF2C_RNAseq
GTF_DIR="$BASE_DIR/genome_index/annotation"

mkdir -p "$GTF_DIR"
cd "$GTF_DIR"

echo "Downloading GENCODE GTF annotation file..."

# Download GENCODE v44 GTF (matches chr1, chr2 format)
wget "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz"

# Check if download was successful
if [ $? -eq 0 ]; then
    echo "Download successful, extracting GTF file..."
    gunzip gencode.v44.annotation.gtf.gz
    echo "GTF file ready: $GTF_DIR/gencode.v44.annotation.gtf"
else
    echo "Error: GTF download failed"
    exit 1
fi

# Verify the file has chr prefix
echo "Checking chromosome format..."
head -100 gencode.v44.annotation.gtf | grep -E "^chr[0-9XY]" | head -5

echo "GTF download complete"
