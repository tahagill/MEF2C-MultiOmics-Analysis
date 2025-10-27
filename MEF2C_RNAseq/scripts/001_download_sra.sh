#!/bin/bash

# RNA-seq SRA download and conversion script
BASE_DIR=~/pheonix/MEF2C_RNAseq
RAW_SRA_DIR="$BASE_DIR/data/raw_sra"
FASTQ_DIR="$BASE_DIR/data/raw_fastq"
LOG_DIR="$BASE_DIR/logs"
ACCESSION_FILE="$BASE_DIR/data/acession_list/SRR_Acc_List.txt"

# Create directories if they don't exist
mkdir -p "$RAW_SRA_DIR" "$FASTQ_DIR" "$LOG_DIR"

# Check if accession file exists
if [ ! -f "$ACCESSION_FILE" ]; then
    echo "Error: Accession file not found at $ACCESSION_FILE"
    echo "Make sure SRR_Acc_List.txt is in the acession_list directory"
    exit 1
fi

cd "$RAW_SRA_DIR" || exit

echo "Starting download of single-end RNA-seq samples"
echo "Log file: $LOG_DIR/download.log"

# Read each SRR ID from the accession list
while IFS= read -r SRR; do
    # Skip empty lines
    if [ -z "$SRR" ]; then
        continue
    fi
    
    echo "Processing $SRR..."
    echo "$(date): Processing $SRR" >> "$LOG_DIR/download.log"

    # Download SRA file
    prefetch "$SRR"

    # Convert to FASTQ - single end 
    echo "Converting $SRR to FASTQ..."
    fasterq-dump "$SRR" -O "$FASTQ_DIR"

    # Check if conversion was successful
    if [ $? -eq 0 ]; then
        echo "$SRR completed successfully"
        echo "$(date): $SRR completed" >> "$LOG_DIR/download.log"
    else
        echo "Warning: $SRR conversion may have failed"
        echo "$(date): WARNING - $SRR conversion may have failed" >> "$LOG_DIR/download.log"
    fi
    
done < "$ACCESSION_FILE"

echo "All samples processed"
echo "Check $LOG_DIR/download.log for details"
