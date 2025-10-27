# MEF2C RNA-seq Analysis in Human Microglia

Computational pipeline for analyzing transcriptomic consequences of MEF2C knockout in iPSC-derived microglia. This repository contains the RNA-seq analysis component of my integrated multi-omics study investigating MEF2C's role in coordinating microglial immune and synaptic programs.

## Background

MEF2C haploinsufficiency causes a clinically recognizable neurodevelopmental syndrome featuring intellectual disability, seizures, and autism spectrum behaviors. While MEF2C is established in neuronal and cardiac development, its specific transcriptional programs in microglia—the brain's immune cells critical for synaptic pruning—remain poorly characterized. This RNA-seq analysis identifies MEF2C-dependent gene expression changes and integrates them with ChIP-seq binding data to define direct regulatory targets.

**Key Results:**
- 755 significantly differentially expressed genes following MEF2C knockout (FDR < 0.05)
- Profound downregulation of microglia-enriched genes including ADAMDEC1 (log₂FC = -4.76) and CARD11 (log₂FC = -5.16)
- Complex regulation of Fc gamma receptors with FCGR3A upregulation (+2.82 log₂FC) amid broad immune suppression
- 69 high-confidence direct MEF2C targets identified through ChIP-seq integration (1.59-fold enrichment, p = 8.87e-05)
- Strong enrichment for Fc-γ receptor signaling (p = 3.11e-07) and synaptic organization pathways

## Repository Organization

```
MEF2C_RNAseq/
│
├── scripts/                          # Sequential analysis pipeline
│   ├── 001_download_sra.sh           # SRA data acquisition
│   ├── 002_fastqc_rawreads.sh        # Initial quality control
│   ├── 003_trimgalore_rawreads.sh    # Adapter trimming
│   ├── 004b_hisat2_alignment_fixed.sh # Splice-aware alignment
│   ├── 005_download_GTF_ENCODE.sh    # Annotation acquisition
│   ├── 006b_feature_counts_hisat2.sh # Read counting
│   ├── 007b_deseq2_hisat.R          # Differential expression (DESeq2)
│   ├── 008f_deseq2_viz.R            # Visualization generation
│   ├── 009_chipseq_integration.R     # Multi-omics target validation
│   ├── 011b_go_kegg_fullDeg_analysis.R # Functional enrichment
│   ├── 012d_kegg_pathway_diagram.sh  # KEGG pathway visualization
│   ├── 013_GSEA_validation.R         # Gene set enrichment analysis
│   ├── 016_GSEA_visualizations_CORRECTED.R # GSEA visualization
│   └── FINAL_PIPELINE_CHECK.sh       # Pipeline validation
│
├── data/
│   ├── raw_sra/                      # Original SRA files
│   ├── raw_fastq/                    # Converted FASTQ files  
│   ├── trimmed_fastq/                # Quality-controlled reads
│   ├── aligned_hisat2/               # Processed BAM files
│   ├── counts/                       # Gene count matrices
│   ├── metadata/                     # Sample information
│   └── acession_list/                # SRA accessions
│
├── genome_index/
│   ├── hisat2/grch38/                # HISAT2 genome index
│   ├── annotation/                   # Gencode v44 annotations
│   └── hg38/                         # Reference genome files
│
├── results/
│   ├── differential_expression_hisat2/ # Core DE results
│   ├── functional_enrichment_hisat2_CORRECTED/ # Pathway analysis
│   ├── integration_chipseq_CORRECTED/ # Multi-omics integration
│   ├── visualization_hisat2_CORRECTED/ # Publication figures
│   └── qc/                           # Quality control reports
│
└── logs/                             # Pipeline execution logs
```

## Data Source

**Public RNA-seq Data:**
- **Repository**: NCBI Sequence Read Archive (SRA)
- **Accessions**: SRR29487748-SRR29487750, SRR29487754 (KO), SRR29487762-SRR29487763, SRR29487766, SRR29487768 (WT)
- **Samples**: 8 total (4 biological replicates × 2 genotypes)
  - Wild-type MEF2C+/+ (n=4)
  - Knockout MEF2C−/− (n=4)
- **Cell Type**: Human iPSC-derived microglia (isogenic background)
- **Design**: Balanced comparison within 18GB RAM constraints

## System Requirements

### Hardware
- **RAM**: 18GB minimum (analysis optimized for this constraint)
- **Storage**: ~80GB for raw data, alignments, and outputs
- **OS**: Ubuntu Linux (tested on 20.04 LTS)
- **CPU**: Multi-core recommended for alignment and counting

### Software Dependencies
**Core Analysis Environment:**
- `sra-tools=3.0.0`          # Data download
- `fastqc=0.11.9`            # Quality control
- `multiqc=1.11`             # Aggregate QC reports
- `trimgalore=0.6.7`         # Adapter trimming
- `hisat2=2.2.1`             # Splice-aware alignment
- `samtools=1.15`            # BAM manipulation
- `subread=2.0.1`            # FeatureCounts for read counting
- `R=4.2.0`
  - `DESeq2`                 # Differential expression
  - `clusterProfiler`        # Functional enrichment
  - `fgsea`                  # Gene set enrichment analysis
  - `org.Hs.eg.db`           # Human genome annotation
  - `ggplot2`                # Visualization
  - `EnhancedVolcano`        # Volcano plots
  - `pheatmap`               # Heatmaps

## Installation

1. **Clone Repository**
   ```bash
   git clone https://github.com/tahagill/MEF2C-RNAseq-Analysis.git
   cd MEF2C-RNAseq-Analysis
   ```

2. **Create Conda Environment**
   ```bash
   mamba env create -f environments/rnaseq_analysis.yml
   conda activate rnaseq_analysis
   ```

3. **Download Reference Genome and Index**
   ```bash
   # Download GRCh38 primary assembly and Gencode v44 annotation
   bash scripts/setup_reference.sh
   ```

## Usage

### Automated Pipeline Execution
```bash
# Execute full analysis pipeline
bash scripts/FINAL_PIPELINE_CHECK.sh

# Expected runtime: 12-18 hours depending on hardware
```

### Manual Step-by-Step Execution

**Phase 1: Data Acquisition and QC**
```bash
conda activate rnaseq_analysis

# Download and convert SRA files
bash scripts/001_download_sra.sh

# Initial quality assessment
bash scripts/002_fastqc_rawreads.sh

# Adapter trimming and quality filtering
bash scripts/003_trimgalore_rawreads.sh
```

**Phase 2: Splice-Aware Alignment**
```bash
# Align to GRCh38 with HISAT2 (splice-aware)
bash scripts/004b_hisat2_alignment_fixed.sh

# Critical parameters for proper RNA-seq alignment:
# --max-intronlen 1000000    # Accommodate large human introns
# --dta-cufflinks           # Optimize for transcript assembly
# --no-mixed --no-discordant # Improve alignment specificity
```

**Phase 3: Read Counting and DE Analysis**
```bash
# Generate gene-level counts with featureCounts
bash scripts/006b_feature_counts_hisat2.sh

# Differential expression with DESeq2
Rscript scripts/007b_deseq2_hisat.R

# Note: Includes correction for count matrix reading error
# Initial analysis identified 61,228/61,000 significant genes (error)
# Corrected analysis: 755/61,000 genes significant (FDR < 0.05)
```

**Phase 4: Visualization and QC**
```bash
# Generate PCA, volcano plots, expression heatmaps
Rscript scripts/008f_deseq2_viz.R
```

**Phase 5: Multi-omics Integration**
```bash
# Integrate with ChIP-seq binding data
Rscript scripts/009_chipseq_integration.R

# Output: 69 high-confidence direct targets with statistical validation
```

**Phase 6: Functional Enrichment**
```bash
# GO, KEGG, and Disease Ontology analysis
Rscript scripts/011b_go_kegg_fullDeg_analysis.R

# Gene set enrichment analysis (GSEA)
Rscript scripts/013_GSEA_validation.R
Rscript scripts/016_GSEA_visualizations_CORRECTED.R
```

**Phase 7: Pathway Visualization**
```bash
# Generate KEGG pathway diagrams
bash scripts/012d_kegg_pathway_diagram.sh
```

## Key Outputs

```
results/
├── differential_expression_hisat2/
│   └── MEF2C_KO_vs_WT_full_results_HISAT2.csv  # 755 significant DEGs
│
├── functional_enrichment_hisat2_CORRECTED/
│   ├── GO_Biological_Process_CORRECTED.csv      # Synaptic & immune processes
│   ├── KEGG_Pathways_CORRECTED.csv              # Fc gamma phagocytosis enriched
│   ├── GSEA_MEF2C_significant_CORRECTED.csv     # Coordinated program regulation
│   └── kegg_diagrams/
│       ├── hsa04666.MEF2C_KO_immune_CORRECTED.png  # Fc receptor pathway
│       └── 7 additional pathway visualizations
│
├── integration_chipseq_CORRECTED/
│   ├── ChIPseq_DEG_overlap_genes_CORRECTED.csv  # 69 direct targets
│   └── Integration_enrichment_results_CORRECTED.csv  # Statistical validation
│
├── visualization_hisat2_CORRECTED/
│   ├── volcano_CORRECTED.pdf                    # Differential expression overview
│   ├── pca_CORRECTED.pdf                        # Genotype-driven separation
│   ├── top_degs_CORRECTED.pdf                   # Key regulated genes
│   ├── Integration_overview_CORRECTED.pdf       # Multi-omics integration
│   ├── Validated_targets_volcano_CORRECTED.pdf  # Direct targets highlight
│   ├── Top_validated_targets_CORRECTED.pdf      # Ranked by evidence strength
│   └── Dual_regulation_summary_CORRECTED.pdf    # Integrated model figure
│
└── qc/
    ├── fastqc/                                  # Raw read quality
    ├── trimmed/                                 # Post-trimming quality
    └── multiqc_report.html                      # Aggregate QC metrics
```

## Analysis Parameters

### Alignment (HISAT2)
- **Mode**: Splice-aware alignment for RNA-seq
- **Max intron length**: 1,000,000 bp (human genome)
- **Strandness**: Unstranded (auto-detected)
- **Discordant pairs**: Filtered out for specificity

### Read Counting (featureCounts)
- **Feature**: exons
- **Attribute**: gene_name
- **Annotation**: Gencode v44
- **Strand specificity**: 0 (unstranded)
- **Minimum mapping quality**: 10

### Differential Expression (DESeq2)
- **Design**: ~ condition (WT vs KO)
- **Filtering**: Base mean > 10
- **Significance**: FDR < 0.05 (Benjamini-Hochberg)
- **Fold change**: Unfiltered (all changes reported)

### Functional Enrichment
- **Background**: All expressed genes
- **p-value adjustment**: Benjamini-Hochberg FDR
- **Minimum set size**: 10 genes
- **Maximum set size**: 500 genes

### Integration Analysis
- **Overlap test**: Hypergeometric distribution
- **Significance**: p < 0.05 for enrichment
- **Validation**: 69 genes with both binding and expression changes

## Quality Control Metrics

### Sequencing Statistics
- **Total reads**: 158M raw → 156M trimmed (98.7% retention)
- **Alignment rate**: >98% across all samples
- **Splice junction detection**: 5-6% of reads (expected for RNA-seq)
- **GC content**: 45-48% (typical for mammalian transcriptomes)

### Sample Quality
- **Genotype separation**: 60% variance along PC1 (clear batch effect)
- **Replicate consistency**: Tight clustering within genotypes
- **Library complexity**: Excellent (no PCR duplicates detected)

### Expression Characteristics
- **Genes detected**: ~25,000 per sample
- **Expression range**: 0 - 200,000 counts per gene
- **Dispersion estimates**: Within expected ranges for biological replicates

## Computational Considerations

### Memory Optimization
The analysis was designed for 18GB RAM constraints:
- **Strategy**: HISAT2 alignment with efficient memory usage
- **Counting**: featureCounts with minimal memory footprint
- **DESeq2**: Standard implementation without memory issues
- **Validation**: Error correction documented (count matrix issue)

### Critical Error Correction
**Documented Issue**: Initial analysis used incorrect column indexing in count matrix, resulting in biologically implausible results (61,228/61,000 significant genes).

**Correction**: Proper column specification (columns 7-14 instead of 6-13) yielded biologically meaningful results (755/61,000 significant genes).

### Runtime Estimates
On Ubuntu 20.04 with 18GB RAM and 8 CPU cores:
- **Data download**: 1-2 hours
- **QC and trimming**: 1 hour
- **Alignment**: 2-3 hours
- **Counting**: 30 minutes
- **DE analysis**: 1 hour
- **Enrichment**: 1-2 hours
- **Visualization**: 1 hour
- **Total**: ~12-18 hours

## Interpretation Guidelines

### Key Biological Insights
1. **MEF2C as Master Regulator**: Coordinates both immune effector functions and synaptic interaction programs in microglia
2. **Dual Regulatory Role**: Direct control of Fc receptor signaling (phagocytosis) and synaptic adhesion molecules (neuron-glia communication)
3. **Compensatory Mechanisms**: FCGR3A upregulation suggests feedback regulation to maintain phagocytic capacity
4. **Disease Relevance**: Strong enrichment for synaptopathy (80.35-fold) and autism genes connects microglial dysfunction to MEF2C syndrome

### Technical Validation
- **Multi-omics integration**: 69 direct targets statistically validated (p = 8.87e-05)
- **Independent confirmation**: GSEA validates coordinated program regulation
- **Quality metrics**: Exceptional alignment rates, library complexity, and replicate consistency

### Limitations and Considerations
- **iPSC-derived model**: May not capture full complexity of brain microglia
- **Single timepoint**: Developmental dynamics not assessed
- **Compensatory mechanisms**: Complex regulatory dynamics require further investigation
- **Functional validation**: Wet-lab experiments needed to confirm biological effects

## Troubleshooting

### Common Issues

**Memory Errors During Alignment**
```bash
# Reduce thread count in HISAT2
hisat2 -p 4 ...  # Instead of -p 8
```

**DESeq2 Convergence Warnings**
```bash
# In R: Increase number of iterations
DESeq(dds, betaPrior=TRUE, fitType="parametric", minReplicatesForReplace=Inf)
```

**FeatureCounts Column Error**
```bash
# Ensure correct column specification in count matrix
# Use columns 7-14 for 8 samples, not 6-13
```

**GSEA Memory Issues**
```bash
# Reduce permutation count for large gene sets
fgseaMultilevel(..., maxSize=500, nPermSimple=10000)
```

## Citation

If you use this analysis pipeline or adapt the approach, please cite:

```
Ahmad, T. (2024). Integrated Multi-omics Reveals MEF2C as a Direct Regulator 
of Microglial Immune and Synaptic Programs. Undergraduate Thesis, 
Middle East Technical University, Department of Biological Sciences.

GitHub: https://github.com/tahagill/MEF2C-RNAseq-Analysis
```

## Reproducibility

This analysis is fully reproducible using:
- Sequential numbered scripts with documented parameters
- Public data accessions and metadata
- Version-controlled environment specifications
- Comprehensive quality control reports

Expected results should match within normal computational variance (< 5% for count-based metrics).

## License

**Code**: MIT License - free to use, modify, and distribute with attribution  
**Data**: Original RNA-seq data publicly available through NCBI SRA

## Contact

**Author**: Taha Ahmad  
**Institution**: Middle East Technical University  
**Department**: Biological Sciences  
**Project Type**: Undergraduate Thesis (Independent Computational Research)  
**GitHub**: @tahagill

*Note: This represents independent undergraduate computational research performed entirely on personal computing resources. All data sources are publicly available. This work is not affiliated with or endorsed by any institution and was conducted as an independent academic project.*

**Last Updated**: October 2024
