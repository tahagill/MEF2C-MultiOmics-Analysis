#!/usr/bin/env Rscript

# Visualizations for ChIP-seq + RNA-seq Integration Results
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

cat("Creating integration visualizations...\n")

## PLOT 1: Integration Overview - Venn-style Bar Plot
chip_total <- 1148
deg_total <- 781
overlap_count <- nrow(overlap_genes)

viz_data <- data.frame(
  Category = c("ChIP-seq only", "Overlap\n(Validated Targets)", "RNA-seq only"),
  Count = c(chip_total - overlap_count, overlap_count, deg_total - overlap_count),
  Fill = c("ChIP_only", "Overlap", "RNA_only")
)

p1 <- ggplot(viz_data, aes(x = Category, y = Count, fill = Fill)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = Count), vjust = -0.5, size = 6, fontface = "bold") +
  scale_fill_manual(values = c("ChIP_only" = "#1f77b4", "Overlap" = "#ff7f0e", "RNA_only" = "#2ca02c")) +
  labs(title = "ChIP-seq + RNA-seq Integration",
       subtitle = paste("69 validated targets | 1.54-fold enrichment | p = 0.00024"),
       x = "Gene Set",
       y = "Number of Genes") +
  theme_minimal() +
  theme(legend.position = "none",
        plot.title = element_text(size = 16, face = "bold"),
        plot.subtitle = element_text(size = 12, color = "gray40"))

ggsave(file.path(output_dir, "Integration_overview.pdf"), p1, width = 8, height = 6)

## PLOT 2: Validated Targets Volcano Plot
rnaseq_data$validated <- ifelse(rnaseq_data$gene %in% overlap_genes$gene, "Validated Target", "Other")

p2 <- ggplot(rnaseq_data, aes(x = log2FoldChange, y = -log10(pvalue))) +
  geom_point(aes(color = validated, alpha = validated), size = 1.2) +
  geom_point(data = subset(rnaseq_data, gene == "DSCAM"), 
             color = "red", size = 4, shape = 18) +
  geom_text_repel(data = subset(rnaseq_data, validated == "Validated Target" & abs(log2FoldChange) > 2),
                  aes(label = gene), color = "red", size = 3, 
                  box.padding = 0.3, max.overlaps = 20) +
  geom_text_repel(data = subset(rnaseq_data, gene == "DSCAM"),
                  aes(label = "DSCAM\n(Strongest Hit)"), color = "red", size = 4,
                  fontface = "bold", box.padding = 0.8) +
  scale_color_manual(values = c("Validated Target" = "red", "Other" = "gray60")) +
  scale_alpha_manual(values = c("Validated Target" = 0.9, "Other" = 0.4)) +
  labs(title = "Validated MEF2C Targets in Differential Expression",
       subtitle = "Red points: ChIP-seq bound genes that show expression changes",
       x = "Log2 Fold Change (KO vs WT)",
       y = "-Log10 P-value") +
  theme_minimal()

ggsave(file.path(output_dir, "Validated_targets_volcano.pdf"), p2, width = 10, height = 8)

## PLOT 3: Top Validated Targets - Effect Sizes
top_validated <- overlap_genes[order(abs(overlap_genes$log2FoldChange), decreasing = TRUE), ][1:15, ]

p3 <- ggplot(top_validated, aes(x = reorder(gene, log2FoldChange), y = log2FoldChange, fill = log2FoldChange)) +
  geom_col() +
  geom_text(aes(label = sprintf("%.1f", log2FoldChange)), 
            hjust = ifelse(top_validated$log2FoldChange > 0, -0.2, 1.2), 
            size = 3.5) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
  coord_flip() +
  labs(title = "Top Validated MEF2C Targets by Effect Size",
       subtitle = "69 genes with ChIP-seq binding + expression changes",
       x = "Gene",
       y = "Log2 Fold Change (KO vs WT)") +
  theme_minimal() +
  theme(legend.position = "none")

ggsave(file.path(output_dir, "Top_validated_targets.pdf"), p3, width = 9, height = 6)

## PLOT 4: DSCAM Focus - Your Star Finding
dscam_data <- overlap_genes[overlap_genes$gene == "DSCAM", ]

p4 <- ggplot(dscam_data, aes(x = "", y = log2FoldChange)) +
  geom_point(size = 8, color = "red", shape = 18) +
  geom_text(aes(label = paste("DSCAM\n", round(log2FoldChange, 1), "fold")), 
            vjust = -1.5, size = 5, fontface = "bold") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  ylim(min(overlap_genes$log2FoldChange) - 1, max(overlap_genes$log2FoldChange) + 1) +
  labs(title = "DSCAM: Strongest Validated MEF2C Target",
       subtitle = "ChIP-seq: 3 binding sites | RNA-seq: 5.7-fold downregulation",
       x = "",
       y = "Log2 Fold Change") +
  theme_minimal() +
  theme(axis.text.x = element_blank())

ggsave(file.path(output_dir, "DSCAM_star_finding.pdf"), p4, width = 6, height = 6)

## PLOT 5: Simple Validated Targets Heatmap (Fixed)
# Load normalized counts
count_file <- file.path(base_dir, "data/counts/gene_counts.txt")
count_data <- read.delim(count_file, skip = 1, row.names = 1, check.names = FALSE)
count_matrix <- count_data[, 6:13]
colnames(count_matrix) <- c("KO1", "KO2", "KO3", "KO4", "WT1", "WT2", "WT3", "WT4")

# Get top 30 validated targets for cleaner heatmap
top_30 <- overlap_genes[order(abs(overlap_genes$log2FoldChange), decreasing = TRUE), ][1:30, ]
heatmap_counts <- count_matrix[top_30$gene, ]

# Simple heatmap without complex annotations
p5 <- pheatmap(log2(heatmap_counts + 1),
               scale = "row",
               main = "Top 30 Validated MEF2C Targets\nExpression Patterns",
               show_rownames = TRUE,
               fontsize_row = 8,
               fontsize_col = 10,
               clustering_method = "complete")

save_pheatmap_pdf <- function(x, filename) {
  pdf(filename, width = 10, height = 8)
  grid::grid.newpage()
  grid::grid.draw(x$gtable)
  dev.off()
}
save_pheatmap_pdf(p5, file.path(output_dir, "Validated_targets_heatmap.pdf"))

cat("Integration visualizations complete!\n")
cat("Created 5 figures for your manuscript:\n")
cat("1. Integration_overview.pdf - Venn-style bar plot\n")
cat("2. Validated_targets_volcano.pdf - Targets in context\n") 
cat("3. Top_validated_targets.pdf - Effect sizes\n")
cat("4. DSCAM_star_finding.pdf - Your strongest finding\n")
cat("5. Validated_targets_heatmap.pdf - Expression patterns (top 30)\n")
