#!/bin/bash

# Generate count matrix from HISAT2 aligned BAM files
BASE_DIR=~/pheonix/MEF2C_RNAseq
BAM_DIR="$BASE_DIR/data/aligned_hisat2"
COUNT_DIR="$BASE_DIR/data/counts"
GTF_FILE="$BASE_DIR/genome_index/annotation/gencode.v44.nochr.gtf"

mkdir -p "$COUNT_DIR"

echo "Starting read counting with featureCounts (HISAT2 alignments)..."

# Run featureCounts on all HISAT2 sorted BAM files
featureCounts -T 8 -t exon -g gene_name \
    -a "$GTF_FILE" \
    -o "$COUNT_DIR/gene_counts_hisat2.txt" \
    "$BAM_DIR"/*_sorted.bam

# Check if counting was successful
if [ $? -eq 0 ]; then
    echo "Read counting completed successfully"
    echo "Count file: $COUNT_DIR/gene_counts_hisat2.txt"
    
    # Show basic stats
    echo "Count matrix summary:"
    wc -l "$COUNT_DIR/gene_counts_hisat2.txt"
    echo "First few lines:"
    head -5 "$COUNT_DIR/gene_counts_hisat2.txt" | cut -f1-5
else
    echo "Error: Read counting failed"
    exit 1
fi

echo "HISAT2 counting complete"
