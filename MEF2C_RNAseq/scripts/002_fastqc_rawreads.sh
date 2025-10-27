#!/bin/bash

# FastQC analysis for single-end RNA-seq data
BASE_DIR=~/pheonix/MEF2C_RNAseq
FASTQ_DIR="$BASE_DIR/data/raw_fastq"
QC_DIR="$BASE_DIR/results/qc/fastqc"

mkdir -p "$QC_DIR"

echo "Running FastQC on single-end RNA-seq files"
echo "Input directory: $FASTQ_DIR"

# Run FastQC on all fastq files
fastqc "$FASTQ_DIR"/*.fastq -o "$QC_DIR" -t 4

echo "FastQC complete, running MultiQC..."

# Run MultiQC to aggregate results
multiqc "$QC_DIR" -o "$QC_DIR"

echo "QC analysis complete"
echo "Reports available in: $QC_DIR"
