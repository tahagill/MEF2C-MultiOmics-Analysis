#!/usr/bin/env Rscript

# DESeq2 analysis for MEF2C RNA-seq: WT vs KO microglia
library(DESeq2)
library(tidyverse)

# Set paths
base_dir <- "~/pheonix/MEF2C_RNAseq"
count_file <- file.path(base_dir, "data/counts/gene_counts.txt")
output_dir <- file.path(base_dir, "results/differential_expression")

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

cat("Loading count data...\n")

# Read the count data - skip the first comment line, use second line as header
count_data <- read.delim(count_file, skip = 1, row.names = 1, check.names = FALSE)

# Extract count matrix (columns 6-13 are the sample counts, since Geneid is now row names)
count_matrix <- count_data[, 6:13]

# Set clean sample names
clean_names <- c("SRR29487748", "SRR29487749", "SRR29487750", "SRR29487754",
                 "SRR29487762", "SRR29487763", "SRR29487766", "SRR29487768")
colnames(count_matrix) <- clean_names

# Create sample information
sample_info <- data.frame(
  sample = colnames(count_matrix),
  condition = ifelse(grepl("SRR294877(62|63|66|68)", colnames(count_matrix)), "WT", "KO"),
  row.names = colnames(count_matrix)
)

cat("Sample setup:\n")
print(sample_info)

# Create DESeq2 object
dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = sample_info,
  design = ~ condition
)

cat("Running DESeq2 analysis...\n")

# Run DESeq2
dds <- DESeq(dds)

# Get results
res <- results(dds, contrast = c("condition", "KO", "WT"))
res <- res[order(res$padj), ]

# Add gene names
res_df <- as.data.frame(res)
res_df$gene <- rownames(res_df)

cat("Differential expression results:\n")
cat("Total genes:", nrow(res_df), "\n")
cat("Significant genes (padj < 0.05):", sum(res_df$padj < 0.05, na.rm = TRUE), "\n")
cat("Up in KO:", sum(res_df$padj < 0.05 & res_df$log2FoldChange > 0, na.rm = TRUE), "\n")
cat("Down in KO:", sum(res_df$padj < 0.05 & res_df$log2FoldChange < 0, na.rm = TRUE), "\n")

# Save results
write.csv(res_df, file.path(output_dir, "MEF2C_KO_vs_WT_full_results.csv"), row.names = FALSE)

sig_genes <- res_df[res_df$padj < 0.05 & !is.na(res_df$padj), ]
write.csv(sig_genes, file.path(output_dir, "MEF2C_KO_vs_WT_significant_genes.csv"), row.names = FALSE)

# Check key ChIP-seq targets
key_genes <- c("ANK3", "NRXN1", "ARID1B", "DSCAM", "CACNB2", "SH3GL2", "NLGN1")
key_results <- res_df[res_df$gene %in% key_genes, ]

cat("\nKey ChIP-seq target genes:\n")
print(key_results)

write.csv(key_results, file.path(output_dir, "MEF2C_ChIPseq_targets_expression.csv"), row.names = FALSE)

cat("\nAnalysis complete. Results saved to:", output_dir, "\n")
