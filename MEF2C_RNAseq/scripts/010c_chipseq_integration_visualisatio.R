#!/usr/bin/env Rscript

# FIXED: ChIP-seq + RNA-seq Integration with CORRECT GENE COLUMN
library(tidyverse)
library(ggrepel)

# Set paths
base_dir <- "~/pheonix/MEF2C_RNAseq"
output_dir <- file.path(base_dir, "results/visualization_hisat2")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Load NEW HISAT2 results
rnaseq_file <- file.path(base_dir, "results/differential_expression_hisat2/MEF2C_KO_vs_WT_full_results_HISAT2.csv")
rnaseq_data <- read.csv(rnaseq_file, stringsAsFactors = FALSE)
rnaseq_data$gene <- gsub('"', '', rnaseq_data$gene)

# Load ChIP-seq targets - FIXED: Use SYMBOL column
chipseq_targets_file <- "~/pheonix/MEF2C_ChIPseq/results/annotations/MEF2C_target_genes_FINAL.csv"
chipseq_targets <- read.csv(chipseq_targets_file, stringsAsFactors = FALSE)

# EXTRACT GENE SYMBOLS FROM CORRECT COLUMN
chipseq_genes <- unique(chipseq_targets$SYMBOL)  # Use SYMBOL column, not geneId!
chipseq_genes <- chipseq_genes[!is.na(chipseq_genes) & chipseq_genes != ""]

cat("=== CORRECTED INTEGRATION ===\n")
cat("RNA-seq genes (first 10):", head(rnaseq_data$gene, 10), "\n")
cat("ChIP-seq SYMBOLs (first 10):", head(chipseq_genes, 10), "\n")
cat("RNA-seq total genes:", nrow(rnaseq_data), "\n")
cat("ChIP-seq unique genes:", length(chipseq_genes), "\n")

# Calculate overlap with CORRECT column
sig_genes <- rnaseq_data %>% filter(padj < 0.05 & !is.na(padj))
overlap_genes <- sig_genes %>% filter(gene %in% chipseq_genes)

cat("Overlap genes:", nrow(overlap_genes), "\n")

if(nrow(overlap_genes) > 0) {
  cat("Overlap gene names:", paste(overlap_genes$gene, collapse=", "), "\n")
}

# Check known targets specifically
known_targets <- c("DSCAM", "ADAMDEC1", "ANK3", "ARID1B", "PIGR", "CARD11")
cat("\n=== KNOWN TARGETS VALIDATION ===\n")
for(target in known_targets) {
  in_rna <- target %in% rnaseq_data$gene
  in_chip <- target %in% chipseq_genes
  cat(sprintf("%s: RNA-seq=%s, ChIP-seq=%s\n", target, in_rna, in_chip))
}

# Calculate enrichment statistics
overlap_count <- nrow(overlap_genes)
chip_total <- length(chipseq_genes)
deg_total <- nrow(sig_genes)
total_genes <- 20000

enrichment_p <- phyper(
  overlap_count - 1, 
  chip_total, 
  total_genes - chip_total, 
  deg_total, 
  lower.tail = FALSE
)

cat("Enrichment p-value:", enrichment_p, "\n")

# Save overlap results
write.csv(overlap_genes, 
          file.path(base_dir, "results/integration_chipseq/ChIPseq_DEG_overlap_genes_HISAT2.csv"),
          row.names = FALSE)

# CREATE VISUALIZATIONS
cat("Creating integration visualizations...\n")

# Define gene categories based on strongest hits
immune_genes <- c("ADAMDEC1", "PIGR", "CARD11", "LY9", "CXCR3", "FCGR3A")
synaptic_genes <- c("DSCAM", "KCNQ3", "GRIN3A", "SYT15", "ANK3")

## PLOT 1: INTEGRATION OVERVIEW
viz_data <- data.frame(
  Category = c("ChIP-seq only", "RNA-seq only", "Validated Targets"),
  Count = c(chip_total - overlap_count, 
            deg_total - overlap_count,
            overlap_count),
  Fill = c("ChIP_only", "RNA_only", "Validated")
)

p1 <- ggplot(viz_data, aes(x = Category, y = Count, fill = Fill)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = Count), vjust = -0.5, size = 5, fontface = "bold") +
  scale_fill_manual(values = c("ChIP_only" = "#1f77b4", "RNA_only" = "#2ca02c", "Validated" = "red")) +
  labs(title = "MEF2C Functional Target Validation",
       subtitle = sprintf("HISAT2 Analysis: %d validated targets | p = %.2e", 
                         overlap_count, enrichment_p),
       x = "Gene Category",
       y = "Number of Genes") +
  theme_minimal() +
  theme(legend.position = "none")

ggsave(file.path(output_dir, "Integration_overview_HISAT2.pdf"), p1, width = 8, height = 6)

## PLOT 2: VALIDATED TARGETS VOLCANO
if(nrow(overlap_genes) > 0) {
  # Categorize validated targets
  overlap_genes$category <- "Other"
  overlap_genes$category[overlap_genes$gene %in% immune_genes] <- "Immune"
  overlap_genes$category[overlap_genes$gene %in% synaptic_genes] <- "Synaptic"
  
  p2 <- ggplot(rnaseq_data, aes(x = log2FoldChange, y = -log10(padj))) +
    geom_point(aes(color = ifelse(padj < 0.05, "Significant", "Not significant")), 
               alpha = 0.3, size = 1) +
    geom_point(data = overlap_genes, 
               aes(color = category, shape = category), size = 3) +
    geom_text_repel(data = overlap_genes,
                    aes(label = gene, color = category), 
                    size = 3, box.padding = 0.5, max.overlaps = 20) +
    scale_color_manual(values = c("Significant" = "gray60", "Not significant" = "gray80",
                                 "Immune" = "red", "Synaptic" = "blue", "Other" = "orange")) +
    scale_shape_manual(values = c("Immune" = 17, "Synaptic" = 15, "Other" = 18)) +
    labs(title = "Validated MEF2C Targets: Direct Binding + Expression",
         subtitle = sprintf("%d ChIP-seq targets show differential expression", overlap_count),
         x = "Log2 Fold Change (KO vs WT)",
         y = "-Log10 Adjusted P-value") +
    theme_minimal()
  
  ggsave(file.path(output_dir, "Validated_targets_volcano_HISAT2.pdf"), p2, width = 12, height = 8)
  
  ## PLOT 3: TOP VALIDATED TARGETS
  top_validated <- overlap_genes %>% 
    arrange(desc(abs(log2FoldChange))) %>% 
    head(min(15, nrow(overlap_genes)))
  
  p3 <- ggplot(top_validated, aes(x = reorder(gene, log2FoldChange), y = log2FoldChange, fill = category)) +
    geom_col() +
    geom_text(aes(label = sprintf("%.1f", log2FoldChange)), 
              hjust = ifelse(top_validated$log2FoldChange > 0, -0.2, 1.2), 
              size = 3.5, fontface = "bold") +
    scale_fill_manual(values = c("Immune" = "red", "Synaptic" = "blue", "Other" = "orange")) +
    coord_flip() +
    labs(title = "Strongest Validated MEF2C Targets",
         subtitle = "Direct binding evidence + expression changes in KO",
         x = "Gene",
         y = "Log2 Fold Change (KO vs WT)") +
    theme_minimal() +
    theme(legend.position = "bottom")
  
  ggsave(file.path(output_dir, "Top_validated_targets_HISAT2.pdf"), p3, width = 10, height = 7)
}

cat("=== INTEGRATION COMPLETE ===\n")
cat("ChIP-seq targets:", chip_total, "\n")
cat("RNA-seq DEGs:", deg_total, "\n")
cat("Validated targets:", overlap_count, "\n")
cat("Enrichment p-value:", sprintf("%.2e", enrichment_p), "\n")
cat("Output directory:", output_dir, "\n")
