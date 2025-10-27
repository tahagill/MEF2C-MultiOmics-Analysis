#!/usr/bin/env Rscript

# DESeq2 analysis for MEF2C RNA-seq: WT vs KO microglia (HISAT2 VERSION)
library(DESeq2)
library(tidyverse)

# Set paths - UPDATED FOR HISAT2
base_dir <- "~/pheonix/MEF2C_RNAseq"
count_file <- file.path(base_dir, "data/counts/gene_counts_hisat2.txt")  # ← CHANGED
output_dir <- file.path(base_dir, "results/differential_expression_hisat2")  # ← NEW DIRECTORY

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

cat("=== DESeq2 ANALYSIS WITH HISAT2 COUNTS ===\n")
cat("Input:", count_file, "\n")
cat("Output:", output_dir, "\n\n")

cat("Loading HISAT2 count data...\n")

# Read the count data - skip the first comment line, use second line as header
count_data <- read.delim(count_file, skip = 1, row.names = 1, check.names = FALSE)

# Extract count matrix (columns 6-13 are the sample counts)
count_matrix <- count_data[, 7:14]

# Set clean sample names (same as before)
clean_names <- c("SRR29487748", "SRR29487749", "SRR29487750", "SRR29487754",
                 "SRR29487762", "SRR29487763", "SRR29487766", "SRR29487768")
colnames(count_matrix) <- clean_names

# Create sample information (same as before)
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

cat("Running DESeq2 analysis with HISAT2 counts...\n")

# Run DESeq2
dds <- DESeq(dds)

# Get results
res <- results(dds, contrast = c("condition", "KO", "WT"))
res <- res[order(res$padj), ]

# Add gene names
res_df <- as.data.frame(res)
res_df$gene <- rownames(res_df)

cat("\n=== DIFFERENTIAL EXPRESSION RESULTS (HISAT2) ===\n")
cat("Total genes:", nrow(res_df), "\n")
cat("Significant genes (padj < 0.05):", sum(res_df$padj < 0.05, na.rm = TRUE), "\n")
cat("Up in KO:", sum(res_df$padj < 0.05 & res_df$log2FoldChange > 0, na.rm = TRUE), "\n")
cat("Down in KO:", sum(res_df$padj < 0.05 & res_df$log2FoldChange < 0, na.rm = TRUE), "\n")

# Save results with HISAT2 suffix
write.csv(res_df, file.path(output_dir, "MEF2C_KO_vs_WT_full_results_HISAT2.csv"), row.names = FALSE)

sig_genes <- res_df[res_df$padj < 0.05 & !is.na(res_df$padj), ]
write.csv(sig_genes, file.path(output_dir, "MEF2C_KO_vs_WT_significant_genes_HISAT2.csv"), row.names = FALSE)

# Check key genes - UPDATED WITH IMMUNE FOCUS
key_immune_genes <- c("ADAMDEC1", "PIGR", "CARD11", "LY9", "CXCR3", "FCGR3A", "FCGR3B")
key_synaptic_genes <- c("DSCAM", "KCNQ3", "ANK3", "NRXN1", "ARID1B")
key_genes <- c(key_immune_genes, key_synaptic_genes)

key_results <- res_df[res_df$gene %in% key_genes, ]

cat("\n=== KEY GENE EXPRESSION (HISAT2) ===\n")
cat("Immune genes:\n")
print(key_results[key_results$gene %in% key_immune_genes, ])
cat("\nSynaptic genes:\n")
print(key_results[key_results$gene %in% key_synaptic_genes, ])

write.csv(key_results, file.path(output_dir, "MEF2C_key_targets_expression_HISAT2.csv"), row.names = FALSE)

# Quick comparison with old results if available
old_sig_file <- file.path(base_dir, "results/differential_expression/MEF2C_KO_vs_WT_significant_genes.csv")
if (file.exists(old_sig_file)) {
  cat("\n=== COMPARISON WITH BOWTIE2 RESULTS ===\n")
  old_sig <- read.csv(old_sig_file)
  cat("Bowtie2 significant genes:", nrow(old_sig), "\n")
  cat("HISAT2 significant genes:", nrow(sig_genes), "\n")
  cat("Overlap:", length(intersect(old_sig$gene, sig_genes$gene)), "\n")
}

cat("\n🎉 HISAT2 DESeq2 analysis complete!\n")
cat("Results saved to:", output_dir, "\n")
cat("Files created:\n")
cat("- MEF2C_KO_vs_WT_full_results_HISAT2.csv\n")
cat("- MEF2C_KO_vs_WT_significant_genes_HISAT2.csv\n")
cat("- MEF2C_key_targets_expression_HISAT2.csv\n")
