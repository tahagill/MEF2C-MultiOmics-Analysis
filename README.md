# MEF2C Multi-omics Analysis

Integrated computational analysis of MEF2C transcriptional regulation in human microglia. Combines ChIP-seq and RNA-seq to identify direct regulatory targets and functional consequences of MEF2C deficiency.

## Repository Structure

```
MACS2_multiOmic/
├── MEF2C_ChIPseq/          # Transcription factor binding analysis
├── MEF2C_RNAseq/           # Transcriptomic consequences  
├── MEF2C_multiOmics_analysis.pdf  # Final compiled manuscript
└── README.md               # This file
```

## Quick Start

### ChIP-seq Analysis
```bash
cd MEF2C_ChIPseq
conda activate chipseq_diffbind
bash scripts/run_all.sh
```

### RNA-seq Analysis  
```bash
cd MEF2C_RNAseq
conda activate rnaseq_analysis  
bash scripts/FINAL_PIPELINE_CHECK.sh
```

## Key Findings

### Integrated Results
- **1,258** MEF2C binding sites identified (ChIP-seq)
- **755** differentially expressed genes (RNA-seq)  
- **69** high-confidence direct targets validated
- **Strong enrichment** for Fc-γ receptor signaling (p = 3.11e-07)

### Biological Insights
- MEF2C coordinates both immune and synaptic programs in microglia
- Direct regulation of phagocytic machinery and synaptic adhesion molecules
- Cell-type specific binding patterns explain neurological focus of MEF2C syndrome
- Strong connections to neurodevelopmental disorder mechanisms

## Data Sources

### ChIP-seq
- **Samples**: 9 total (3 WT + 3 HET + 3 KO)
- **Accessions**: SRR35220282-SRR35220292
- **Target**: MEF2C transcription factor

### RNA-seq  
- **Samples**: 8 total (4 WT + 4 KO)
- **Accessions**: SRR29487748-SRR29487768
- **Comparison**: MEF2C knockout vs wild-type

## Analysis Pipeline

### ChIP-seq Workflow
1. **Peak calling** (MACS2) → 1,258 significant peaks
2. **Differential binding** (DiffBind) → genotype-dependent sites
3. **Motif discovery** (MEME) → canonical MEF2C motif validated
4. **Functional enrichment** → synaptic processes and NDD genes

### RNA-seq Workflow  
1. **Differential expression** (DESeq2) → 755 significant DEGs
2. **Pathway analysis** → immune and synaptic programs
3. **Multi-omics integration** → 69 direct targets
4. **Validation** (GSEA) → coordinated program regulation

## System Requirements

- **RAM**: 18GB per analysis
- **Storage**: ~180GB total
- **OS**: Ubuntu Linux
- **Runtime**: 24-48 hours total

## Reproducibility

All analyses include:
- Sequential, numbered scripts
- Conda environment specifications  
- Public data accessions
- Comprehensive QC reports
- Version-controlled results

## Citation

```
Ahmad, T. (2024). Integrated Multi-omics Reveals MEF2C as a Direct Regulator 
of Microglial Immune and Synaptic Programs. Undergraduate Thesis, METU.
```

**Contact**: Taha Ahmad (@tahagill)  
**License**: MIT
