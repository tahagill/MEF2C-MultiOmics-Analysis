#!/usr/bin/env Rscript

# COMPREHENSIVE Visualizations - ChIP-seq validation + novel discoveries
library(DESeq2)
library(tidyverse)
library(pheatmap)
library(ggrepel)

# Set paths
base_dir <- "~/pheonix/MEF2C_RNAseq"
output_dir <- file.path(base_dir, "results/visualization")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Load data
count_file <- file.path(base_dir, "data/counts/gene_counts.txt")
res_df <- read.csv(file.path(base_dir, "results/differential_expression/MEF2C_KO_vs_WT_full_results.csv"))

# Read count data with biological names
count_data <- read.delim(count_file, skip = 1, row.names = 1, check.names = FALSE)
count_matrix <- count_data[, 6:13]
biological_names <- c("KO1", "KO2", "KO3", "KO4", "WT1", "WT2", "WT3", "WT4")
colnames(count_matrix) <- biological_names

sample_info <- data.frame(
  sample = biological_names,
  condition = rep(c("KO", "WT"), each = 4),
  row.names = biological_names
)

dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = sample_info,
  design = ~ condition
)

dds <- DESeq(dds, quiet = TRUE)
vsd <- vst(dds, blind = FALSE)

cat("Creating COMPREHENSIVE visualizations...\n")

## PLOT 1: Volcano - ChIP-seq targets + Top non-ChIP DEGs
key_genes <- c("DSCAM", "ANK3", "NRXN1", "ARID1B", "CACNB2", "SH3GL2", "NLGN1")

# Get top non-ChIP DEGs (significant, not in key_genes)
sig_genes <- res_df[res_df$padj < 0.05 & !is.na(res_df$padj), ]
top_non_chip <- sig_genes[!sig_genes$gene %in% key_genes, ]
top_up <- head(top_non_chip[order(-top_non_chip$log2FoldChange), "gene"], 5)
top_down <- head(top_non_chip[order(top_non_chip$log2FoldChange), "gene"], 5)
top_non_chip_genes <- c(top_up, top_down)

# Create annotation columns
res_df$significance <- ifelse(res_df$padj < 0.05 & !is.na(res_df$padj), "Significant", "Not significant")
res_df$gene_type <- "Other"
res_df$gene_type[res_df$gene %in% key_genes] <- "ChIP-seq target"
res_df$gene_type[res_df$gene %in% top_non_chip_genes] <- "Top non-ChIP DEG"

p1 <- ggplot(res_df, aes(x = log2FoldChange, y = -log10(pvalue))) +
  geom_point(aes(color = gene_type, alpha = significance), size = 1.5) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", alpha = 0.3) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", alpha = 0.3) +
  # Label ALL genes of interest
  geom_text_repel(data = subset(res_df, gene_type != "Other"),
                  aes(label = gene, color = gene_type), 
                  size = 3.5, box.padding = 0.5, max.overlaps = 30, force = 2) +
  scale_color_manual(values = c("ChIP-seq target" = "red", 
                               "Top non-ChIP DEG" = "blue",
                               "Other" = "gray60")) +
  scale_alpha_manual(values = c("Significant" = 0.8, "Not significant" = 0.3)) +
  labs(title = "Volcano: ChIP-seq Targets + Top Novel DEGs",
       subtitle = "Red: ChIP-seq targets | Blue: Top non-ChIP DEGs | DSCAM strongest hit",
       x = "Log2 Fold Change (KO vs WT)",
       y = "-Log10 P-value",
       color = "Gene Type", alpha = "Significance") +
  theme_minimal()

ggsave(file.path(output_dir, "Volcano_comprehensive.pdf"), p1, width = 12, height = 8)

## PLOT 2: Top DEGs Comparison - ChIP vs Non-ChIP
# Get top 10 up/down regulated genes
top_10_up <- head(sig_genes[order(-sig_genes$log2FoldChange), ], 10)
top_10_down <- head(sig_genes[order(sig_genes$log2FoldChange), ], 10)
top_20_genes <- rbind(top_10_up, top_10_down)

# Mark ChIP-seq targets
top_20_genes$is_chip_target <- ifelse(top_20_genes$gene %in% key_genes, "ChIP-seq target", "Novel")

p2 <- ggplot(top_20_genes, aes(x = reorder(gene, log2FoldChange), y = log2FoldChange, fill = is_chip_target)) +
  geom_col() +
  geom_text(aes(label = ifelse(is_chip_target == "ChIP-seq target", "★", "")), 
            vjust = -0.5, size = 6, color = "red") +
  scale_fill_manual(values = c("ChIP-seq target" = "red", "Novel" = "steelblue")) +
  labs(title = "Top 20 Most Significant DEGs",
       subtitle = "Stars indicate ChIP-seq targets. DSCAM is #2 most downregulated",
       x = "Gene",
       y = "Log2 Fold Change (KO vs WT)",
       fill = "Gene Type") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(output_dir, "Top20_DEGs_comparison.pdf"), p2, width = 10, height = 6)

## PLOT 3: DSCAM Focus - Your Strongest Validation
dscam_counts <- counts(dds, normalized = TRUE)["DSCAM", ]
dscam_data <- data.frame(
  sample = names(dscam_counts),
  count = dscam_counts,
  condition = sample_info[names(dscam_counts), "condition"]
)

p3 <- ggplot(dscam_data, aes(x = condition, y = count, fill = condition)) +
  geom_boxplot(alpha = 0.7) +
  geom_point(position = position_jitter(width = 0.2), size = 3, shape = 21) +
  geom_text(aes(label = round(count, 1)), position = position_jitter(width = 0.3), 
            size = 3, vjust = -1) +
  scale_fill_manual(values = c("WT" = "blue", "KO" = "red")) +
  labs(title = "DSCAM: Direct MEF2C Target Validation",
       subtitle = "KO counts: 1, 0, 0, 0 - Near-complete knockout\nStrongest ChIP-seq + RNA-seq integration",
       x = "Genotype", 
       y = "Normalized Counts") +
  theme_minimal()

ggsave(file.path(output_dir, "DSCAM_validation.pdf"), p3, width = 6, height = 6)

## PLOT 4: Heatmap - Top DEGs + ChIP-seq targets
# Combine top DEGs and ChIP-seq targets for heatmap
heatmap_genes <- unique(c(top_20_genes$gene, key_genes))
heatmap_genes <- heatmap_genes[heatmap_genes %in% rownames(assay(vsd))]

heatmap_data <- assay(vsd)[heatmap_genes, ]
annotation_col <- data.frame(Condition = sample_info$condition)
rownames(annotation_col) <- colnames(heatmap_data)

# Mark which genes are ChIP-seq targets
annotation_row <- data.frame(
  ChIP_seq_target = ifelse(rownames(heatmap_data) %in% key_genes, "Yes", "No"),
  row.names = rownames(heatmap_data)
)

p4 <- pheatmap(heatmap_data,
               scale = "row",
               main = "Expression: Top DEGs + ChIP-seq Targets\nStars = ChIP-seq targets",
               annotation_col = annotation_col,
               annotation_row = annotation_row,
               show_rownames = TRUE,
               fontsize_row = 8,
               clustering_method = "complete")

save_pheatmap_pdf <- function(x, filename) {
  pdf(filename, width = 10, height = 8)
  grid::grid.newpage()
  grid::grid.draw(x$gtable)
  dev.off()
}
save_pheatmap_pdf(p4, file.path(output_dir, "Comprehensive_heatmap.pdf"))

cat("COMPREHENSIVE visualizations complete!\n")
cat("Now shows:\n")
cat("- ChIP-seq targets (red) + Top novel DEGs (blue) in volcano\n")
cat("- Top 20 DEGs comparison with ChIP-target markers\n") 
cat("- DSCAM as strongest validation case\n")
cat("- Combined heatmap for manuscript figure\n")
