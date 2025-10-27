#!/bin/bash
# HISAT2 Alignment for RNA-seq
# Proper splice-aware alignment for 18GB RAM constraint

set -e  # Exit on any error

# Create output directory
mkdir -p data/aligned_hisat2

# Check if HISAT2 is installed
if ! command -v hisat2 &> /dev/null; then
    echo "ERROR: HISAT2 not installed. Run: conda install -c bioconda hisat2"
    exit 1
fi

echo "=== HISAT2 RNA-seq Alignment ==="
echo "HISAT2 version:"
hisat2 --version
echo ""

# Verify index exists
if [ ! -f "genome_index/hisat2/grch38/genome.1.ht2" ]; then
    echo "ERROR: HISAT2 index not found at genome_index/hisat2/grch38/"
    exit 1
fi

echo "Index verified: genome_index/hisat2/grch38/genome"
echo ""

# Samples to process
samples=("SRR29487748" "SRR29487749" "SRR29487750" "SRR29487754" 
         "SRR29487762" "SRR29487763" "SRR29487766" "SRR29487768")

# Align each sample
for sample in "${samples[@]}"; do
    echo "=== Processing $sample ==="
    
    # Check if input file exists
    if [ ! -f "data/trimmed_fastq/${sample}_trimmed.fq" ]; then
        echo "ERROR: Input file not found: data/trimmed_fastq/${sample}_trimmed.fq"
        exit 1
    fi
    
    echo "Aligning with HISAT2..."
    
    # HISAT2 alignment with splice-aware parameters
    hisat2 -p 8 \
        -x genome_index/hisat2/grch38/genome \
        -U "data/trimmed_fastq/${sample}_trimmed.fq" \
        --max-intronlen 1000000 \
        --dta-cufflinks \
        --no-mixed \
        --no-discordant \
        -S "data/aligned_hisat2/${sample}.sam"
    
    # Check if alignment succeeded
    if [ $? -ne 0 ] || [ ! -s "data/aligned_hisat2/${sample}.sam" ]; then
        echo "ERROR: HISAT2 alignment failed for $sample"
        exit 1
    fi
    
    echo "✓ Alignment successful"
    
    # Convert SAM to sorted BAM
    echo "Converting to sorted BAM..."
    samtools view -@ 8 -bS "data/aligned_hisat2/${sample}.sam" | \
    samtools sort -@ 8 -o "data/aligned_hisat2/${sample}_sorted.bam" -
    
    # Index BAM file
    echo "Indexing BAM..."
    samtools index "data/aligned_hisat2/${sample}_sorted.bam"
    
    # Clean up SAM file
    echo "Cleaning up SAM file..."
    rm "data/aligned_hisat2/${sample}.sam"
    
    # Verify final BAM
    if [ -f "data/aligned_hisat2/${sample}_sorted.bam" ] && [ -f "data/aligned_hisat2/${sample}_sorted.bam.bai" ]; then
        echo "✓ Successfully completed $sample"
        echo "  Output: data/aligned_hisat2/${sample}_sorted.bam"
    else
        echo "ERROR: Final BAM files not created for $sample"
        exit 1
    fi
    
    echo ""
done

echo "🎉 HISAT2 alignment completed for all samples!"
echo "Output directory: data/aligned_hisat2/"
echo ""
echo "Next steps:"
echo "1. Run featureCounts: ./scripts/006_feature_counts_hisat2.sh"
echo "2. Run DESeq2: ./scripts/007_deseq2.R"
