#!/bin/bash

# Adapter trimming for single-end RNA-seq data
BASE_DIR=~/pheonix/MEF2C_RNAseq
RAW_DIR="$BASE_DIR/data/raw_fastq"
TRIMMED_DIR="$BASE_DIR/data/trimmed_fastq"
QC_DIR="$BASE_DIR/results/qc"

mkdir -p "$TRIMMED_DIR"
mkdir -p "$QC_DIR/trimmed"

for file in "$RAW_DIR"/*.fastq; do
    base=$(basename "$file" .fastq)
    echo "Trimming $base..."
    
    trim_galore \
        --quality 20 \
        --length 20 \
        --output_dir "$TRIMMED_DIR" \
        --fastqc \
        --fastqc_args "-o $QC_DIR/trimmed" \
        "$file"
done

echo "Trimming complete for all samples"
