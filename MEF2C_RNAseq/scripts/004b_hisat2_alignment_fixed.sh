#!/bin/bash
# 004b_hisat2_alignment.sh - FIXED PATH VERSION

# Create output directory
mkdir -p data/aligned_hisat2

# Check if HISAT2 is installed
if ! command -v hisat2 &> /dev/null; then
    echo "ERROR: HISAT2 not installed. Run: conda install -c bioconda hisat2"
    exit 1
fi

echo "HISAT2 version:"
hisat2 --version

# Align each sample with low memory settings
for sample in SRR29487748 SRR29487749 SRR29487750 SRR29487754 SRR29487762 SRR29487763 SRR29487766 SRR29487768; do
    echo "Aligning $sample with HISAT2..."
    
    hisat2 -p 8 \
        -x genome_index/hisat2/grch38/genome \
        -U data/trimmed_fastq/${sample}_trimmed.fq \
        --max-intronlen 1000000 \
        --dta-cufflinks \
        --no-mixed \
        --no-discordant \
        -S data/aligned_hisat2/${sample}.sam
    
    # Convert to BAM and sort (memory efficient)
    samtools view -@ 8 -bS data/aligned_hisat2/${sample}.sam | \
    samtools sort -@ 8 -o data/aligned_hisat2/${sample}_sorted.bam -
    
    # Index BAM
    samtools index data/aligned_hisat2/${sample}_sorted.bam
    
    # Clean up SAM to save space
    rm data/aligned_hisat2/${sample}.sam
    
    echo "Completed $sample"
done

echo "HISAT2 alignment complete!"
