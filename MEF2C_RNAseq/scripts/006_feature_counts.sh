#!/bin/bash

# Generate count matrix from aligned BAM files
BASE_DIR=~/pheonix/MEF2C_RNAseq
BAM_DIR="$BASE_DIR/data/aligned_bam"
COUNT_DIR="$BASE_DIR/data/counts"
GTF_FILE="$BASE_DIR/genome_index/annotation/gencode.v44.annotation.gtf"

mkdir -p "$COUNT_DIR"

echo "Starting read counting with featureCounts..."

# Run featureCounts on all sorted BAM files
featureCounts \
    -T 8 \
    -t exon \
    -g gene_name \
    -a "$GTF_FILE" \
    -o "$COUNT_DIR/gene_counts.txt" \
    "$BAM_DIR"/*_sorted.bam

# Check if counting was successful
if [ $? -eq 0 ]; then
    echo "Read counting completed successfully"
    echo "Count file: $COUNT_DIR/gene_counts.txt"
    
    # Show basic stats
    echo "Count matrix summary:"
    wc -l "$COUNT_DIR/gene_counts.txt"
    head -5 "$COUNT_DIR/gene_counts.txt" | cut -f1-5
else
    echo "Error: Read counting failed"
    exit 1
fi

echo "Counting complete"
