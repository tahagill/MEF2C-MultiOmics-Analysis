#!/usr/bin/env Rscript

# Integration Analysis: ChIP-seq + RNA-seq Overlap
# Uses ACTUAL 1,148 ChIP-seq target genes
library(tidyverse)

# Set paths
base_dir <- "~/pheonix/MEF2C_RNAseq"
output_dir <- file.path(base_dir, "results/integration_chipseq")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

cat("Running ChIP-seq + RNA-seq Integration Analysis...\n")

# Load RNA-seq results
rnaseq_file <- file.path(base_dir, "results/differential_expression/MEF2C_KO_vs_WT_full_results.csv")
rnaseq_data <- read.csv(rnaseq_file)

# Load ACTUAL ChIP-seq target genes
chipseq_file <- "~/pheonix/MEF2C_ChIPseq/results/annotations/MEF2C_target_genes_FINAL.csv"
chipseq_data <- read.csv(chipseq_file)

# Get unique gene symbols from ChIP-seq (remove duplicates from multiple binding sites)
chip_genes <- unique(chipseq_data$SYMBOL)
chip_genes <- chip_genes[!is.na(chip_genes)]  # Remove NA values

# Define gene sets
## RNA-seq: Significant DEGs
deg_genes <- rnaseq_data$gene[rnaseq_data$padj < 0.05 & !is.na(rnaseq_data$padj)]

cat("Gene Set Sizes:\n")
cat("DEGs (RNA-seq):", length(deg_genes), "genes\n")
cat("ChIP-seq targets:", length(chip_genes), "genes\n")

# Calculate overlap
overlap_genes <- intersect(chip_genes, deg_genes)

cat("\nOVERLAP RESULTS:\n")
cat("Genes in overlap:", length(overlap_genes), "\n")
cat("Overlap genes:", paste(overlap_genes, collapse = ", "), "\n")

# Hypergeometric test for enrichment
total_genes <- 20000  # Approximate protein-coding genes in human genome
chip_genes_count <- length(chip_genes)
deg_count <- length(deg_genes)
overlap_count <- length(overlap_genes)

# Expected overlap by chance
expected_overlap <- (chip_genes_count / total_genes) * deg_count

# Hypergeometric test
p_value <- phyper(
  q = overlap_count - 1,  # P(X >= overlap_count)
  m = chip_genes_count,   # ChIP-seq targets
  n = total_genes - chip_genes_count,  # Other genes
  k = deg_count,          # DEGs
  lower.tail = FALSE      # Upper tail = more overlap than expected
)

cat("\nENRICHMENT ANALYSIS:\n")
cat("Expected overlap by chance:", round(expected_overlap, 2), "genes\n")
cat("Actual overlap:", overlap_count, "genes\n")
cat("Fold enrichment:", round(overlap_count / expected_overlap, 2), "\n")
cat("Enrichment p-value:", format.pval(p_value, digits = 3), "\n")

# Create results table
results_table <- data.frame(
  Analysis = "ChIP-seq targets in DEGs",
  ChIP_genes = chip_genes_count,
  DEGs = deg_count,
  Overlap = overlap_count,
  Expected = round(expected_overlap, 2),
  Fold_Enrichment = round(overlap_count / expected_overlap, 2),
  P_value = format.pval(p_value, digits = 3)
)

print(results_table)

# Save overlap genes with full expression data
overlap_df <- rnaseq_data[rnaseq_data$gene %in% overlap_genes, ]
write.csv(overlap_df, file.path(output_dir, "ChIPseq_DEG_overlap_genes.csv"), row.names = FALSE)

# Create visualization
viz_data <- data.frame(
  Category = c("ChIP-seq only", "Overlap", "DEGs only"),
  Count = c(
    chip_genes_count - overlap_count,
    overlap_count, 
    deg_count - overlap_count
  )
)

p <- ggplot(viz_data, aes(x = Category, y = Count, fill = Category)) +
  geom_col() +
  geom_text(aes(label = Count), vjust = -0.5, size = 5) +
  scale_fill_manual(values = c("ChIP-seq only" = "blue", "Overlap" = "red", "DEGs only" = "green")) +
  labs(title = "ChIP-seq + RNA-seq Integration",
       subtitle = paste("Overlap:", overlap_count, "genes | Fold enrichment:", round(overlap_count/expected_overlap, 2)),
       x = "Gene Set",
       y = "Number of Genes") +
  theme_minimal() +
  theme(legend.position = "none")

ggsave(file.path(output_dir, "Integration_analysis.pdf"), p, width = 8, height = 6)

# Detailed overlap information
cat("\nDETAILED OVERLAP GENE INFORMATION:\n")
overlap_details <- rnaseq_data[rnaseq_data$gene %in% overlap_genes, 
                               c("gene", "log2FoldChange", "padj")]
print(overlap_details)

# Save comprehensive results
write.csv(results_table, file.path(output_dir, "Integration_enrichment_results.csv"), row.names = FALSE)

cat("\nIntegration analysis complete!\n")
cat("Results saved to:", output_dir, "\n")
cat("Key file: ChIPseq_DEG_overlap_genes.csv - Your validated regulatory targets\n")
