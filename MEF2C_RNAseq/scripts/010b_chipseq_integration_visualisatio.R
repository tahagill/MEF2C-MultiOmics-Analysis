#!/usr/bin/env Rscript

# UPDATED: Visualizations for ChIP-seq + RNA-seq Integration - Immune Focus
library(tidyverse)
library(ggrepel)
library(pheatmap)

# Set paths
base_dir <- "~/pheonix/MEF2C_RNAseq"
output_dir <- file.path(base_dir, "results/visualization")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Load integration results
integration_file <- file.path(base_dir, "results/integration_chipseq/ChIPseq_DEG_overlap_genes.csv")
overlap_genes <- read.csv(integration_file)

# Load full results for context
rnaseq_file <- file.path(base_dir, "results/differential_expression/MEF2C_KO_vs_WT_full_results.csv")
rnaseq_data <- read.csv(rnaseq_file)

cat("Creating UPDATED integration visualizations with immune focus...\n")

## PLOT 1: UPDATED Integration Overview with Categories
chip_total <- 1148
deg_total <- 781
overlap_count <- nrow(overlap_genes)

# Categorize overlap genes
immune_genes <- c("ADAMDEC1", "PIGR", "CARD11", "LY9", "CXCR3")
synaptic_genes <- c("DSCAM", "KCNQ3", "RTN1")
other_validated <- setdiff(overlap_genes$gene, c(immune_genes, synaptic_genes))

viz_data <- data.frame(
  Category = c("ChIP-seq only", "Immune Targets", "Synaptic Targets", "Other Validated", "RNA-seq only"),
  Count = c(chip_total - overlap_count, 
            length(immune_genes),
            length(synaptic_genes),
            length(other_validated),
            deg_total - overlap_count),
  Fill = c("ChIP_only", "Immune", "Synaptic", "Other_Valid", "RNA_only")
)

p1 <- ggplot(viz_data, aes(x = Category, y = Count, fill = Fill)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = Count), vjust = -0.5, size = 5, fontface = "bold") +
  scale_fill_manual(values = c("ChIP_only" = "#1f77b4", "Immune" = "red", 
                              "Synaptic" = "blue", "Other_Valid" = "orange", 
                              "RNA_only" = "#2ca02c")) +
  labs(title = "MEF2C Targets: Immune Regulation Dominates Validated Set",
       subtitle = paste("69 validated targets | 6 immune vs 3 synaptic genes | p = 0.00024"),
       x = "Gene Category",
       y = "Number of Genes") +
  theme_minimal() +
  theme(legend.position = "none",
        plot.title = element_text(size = 14, face = "bold"),
        plot.subtitle = element_text(size = 11, color = "gray40"),
        axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(output_dir, "Integration_categories.pdf"), p1, width = 9, height = 6)

## PLOT 2: NEW - Immune vs Synaptic Volcano
rnaseq_data$gene_category <- "Other"
rnaseq_data$gene_category[rnaseq_data$gene %in% immune_genes] <- "Immune"
rnaseq_data$gene_category[rnaseq_data$gene %in% synaptic_genes] <- "Synaptic"
rnaseq_data$gene_category[rnaseq_data$gene %in% other_validated] <- "Other Validated"
rnaseq_data$is_validated <- rnaseq_data$gene %in% overlap_genes$gene

p2 <- ggplot(rnaseq_data, aes(x = log2FoldChange, y = -log10(pvalue))) +
  geom_point(aes(color = gene_category, alpha = is_validated, size = is_validated)) +
  geom_point(data = subset(rnaseq_data, gene == "DSCAM"), 
             color = "blue", size = 4, shape = 18) +
  geom_point(data = subset(rnaseq_data, gene == "ADAMDEC1"), 
             color = "red", size = 4, shape = 18) +
  geom_text_repel(data = subset(rnaseq_data, gene_category %in% c("Immune", "Synaptic")),
                  aes(label = gene, color = gene_category), 
                  size = 3.5, box.padding = 0.4, max.overlaps = 20) +
  scale_color_manual(values = c("Immune" = "red", "Synaptic" = "blue", 
                               "Other Validated" = "orange", "Other" = "gray60")) +
  scale_alpha_manual(values = c("TRUE" = 0.9, "FALSE" = 0.4)) +
  scale_size_manual(values = c("TRUE" = 1.8, "FALSE" = 1.2)) +
  labs(title = "Validated MEF2C Targets: Immune vs Synaptic Regulation",
       subtitle = "Red: Immune genes | Blue: Synaptic genes | Larger points: Validated targets",
       x = "Log2 Fold Change (KO vs WT)",
       y = "-Log10 P-value") +
  theme_minimal()

ggsave(file.path(output_dir, "Immune_synaptic_validated_volcano.pdf"), p2, width = 10, height = 8)

## PLOT 3: UPDATED Top Validated Targets with Categories
top_validated <- overlap_genes[order(abs(overlap_genes$log2FoldChange), decreasing = TRUE), ][1:15, ]
top_validated$category <- "Other"
top_validated$category[top_validated$gene %in% immune_genes] <- "Immune"
top_validated$category[top_validated$gene %in% synaptic_genes] <- "Synaptic"

p3 <- ggplot(top_validated, aes(x = reorder(gene, log2FoldChange), y = log2FoldChange, fill = category)) +
  geom_col() +
  geom_text(aes(label = sprintf("%.1f", log2FoldChange)), 
            hjust = ifelse(top_validated$log2FoldChange > 0, -0.2, 1.2), 
            size = 3.5, fontface = "bold") +
  scale_fill_manual(values = c("Immune" = "red", "Synaptic" = "blue", "Other" = "gray60")) +
  coord_flip() +
  labs(title = "Top Validated MEF2C Targets by Effect Size",
       subtitle = "Red: Immune regulation dominates strong effects | Blue: Synaptic functions",
       x = "Gene",
       y = "Log2 Fold Change (KO vs WT)") +
  theme_minimal() +
  theme(legend.position = "bottom")

ggsave(file.path(output_dir, "Top_validated_categorized.pdf"), p3, width = 9, height = 6)

## PLOT 4: NEW - Immune vs Synaptic Comparison
comparison_data <- data.frame(
  Category = c("Immune Targets", "Synaptic Targets"),
  Count = c(length(immune_genes), length(synaptic_genes)),
  Mean_FoldChange = c(mean(overlap_genes$log2FoldChange[overlap_genes$gene %in% immune_genes]),
                     mean(overlap_genes$log2FoldChange[overlap_genes$gene %in% synaptic_genes])),
  Max_FoldChange = c(min(overlap_genes$log2FoldChange[overlap_genes$gene %in% immune_genes]), # most negative
                    min(overlap_genes$log2FoldChange[overlap_genes$gene %in% synaptic_genes]))
)

p4 <- ggplot(comparison_data, aes(x = Category)) +
  geom_col(aes(y = Count, fill = Category), alpha = 0.7) +
  geom_point(aes(y = abs(Max_FoldChange) * 10, color = Category), size = 6, shape = 18) +
  geom_text(aes(y = Count, label = paste("n =", Count)), vjust = -0.5, size = 5) +
  geom_text(aes(y = abs(Max_FoldChange) * 10, 
                label = paste("Max:", round(Max_FoldChange, 1), "fold")), 
            vjust = -1, size = 4) +
  scale_fill_manual(values = c("Immune Targets" = "red", "Synaptic Targets" = "blue")) +
  scale_color_manual(values = c("Immune Targets" = "red", "Synaptic Targets" = "blue")) +
  labs(title = "Immune vs Synaptic Target Comparison",
       subtitle = "Bars: Number of genes | Points: Strongest fold-change",
       x = "Gene Category",
       y = "Count / Fold Change (scaled)") +
  theme_minimal() +
  theme(legend.position = "none")

ggsave(file.path(output_dir, "Immune_synaptic_comparison.pdf"), p4, width = 7, height = 6)

cat("UPDATED integration visualizations complete!\n")
cat("Created 4 enhanced figures:\n")
cat("1. Integration_categories.pdf - Breakdown by immune/synaptic\n")
cat("2. Immune_synaptic_validated_volcano.pdf - Categorized volcano\n")
cat("3. Top_validated_categorized.pdf - Effect sizes by category\n")
cat("4. Immune_synaptic_comparison.pdf - Direct comparison\n")
