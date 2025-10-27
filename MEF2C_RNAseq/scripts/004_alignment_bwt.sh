#!/bin/bash

# Align single-end RNA-seq reads to reference genome
BASE_DIR=~/pheonix/MEF2C_RNAseq
TRIMMED_DIR="$BASE_DIR/data/trimmed_fastq"
ALIGNED_DIR="$BASE_DIR/data/aligned_bam"
GENOME_INDEX="$BASE_DIR/genome_index/hg38/bowtie2/GRCh38_noalt_as/GRCh38_noalt_as"

mkdir -p "$ALIGNED_DIR"

for file in "$TRIMMED_DIR"/*_trimmed.fq; do
    base=$(basename "$file" _trimmed.fq)
    echo "Aligning $base..."
    
    # Single-end alignment with bowtie2
    bowtie2 \
        -x "$GENOME_INDEX" \
        -U "$file" \
        --threads 8 \
        --very-sensitive \
        -S "$ALIGNED_DIR/${base}.sam" 2> "$ALIGNED_DIR/${base}_alignment_stats.txt"
    
    # Convert SAM to BAM and sort
    samtools view -bS "$ALIGNED_DIR/${base}.sam" > "$ALIGNED_DIR/${base}.bam"
    samtools sort "$ALIGNED_DIR/${base}.bam" -o "$ALIGNED_DIR/${base}_sorted.bam"
    samtools index "$ALIGNED_DIR/${base}_sorted.bam"
    
    # Remove intermediate files
    rm "$ALIGNED_DIR/${base}.sam"
    rm "$ALIGNED_DIR/${base}.bam"
    
    echo "Finished $base"
done

echo "Alignment complete for all samples"
