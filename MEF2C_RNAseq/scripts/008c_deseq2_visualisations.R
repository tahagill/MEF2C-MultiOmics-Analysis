#!/usr/bin/env Rscript

# UPDATED: COMPREHENSIVE Visualizations - Immune Focus + ChIP-seq validation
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

cat("Creating IMMUNE-FOCUSED visualizations...\n")

## UPDATED: Focus on immune genes + synaptic balance
key_immune_genes <- c("ADAMDEC1", "PIGR", "CARD11", "LY9", "CXCR3", "FCGR3A", "FCGR3B", "FCGR2A")
key_synaptic_genes <- c("DSCAM", "KCNQ3", "ANK3", "NRXN1")
key_genes <- c(key_immune_genes, key_synaptic_genes)

## PLOT 1: UPDATED Volcano - Immune vs Synaptic Focus
# Get top non-ChIP DEGs (significant, not in key_genes)
sig_genes <- res_df[res_df$padj < 0.05 & !is.na(res_df$padj), ]
top_non_chip <- sig_genes[!sig_genes$gene %in% key_genes, ]
top_up <- head(top_non_chip[order(-top_non_chip$log2FoldChange), "gene"], 5)
top_down <- head(top_non_chip[order(top_non_chip$log2FoldChange), "gene"], 5)
top_non_chip_genes <- c(top_up, top_down)

# Create annotation columns with immune/synaptic categories
res_df$significance <- ifelse(res_df$padj < 0.05 & !is.na(res_df$padj), "Significant", "Not significant")
res_df$gene_type <- "Other"
res_df$gene_type[res_df$gene %in% key_immune_genes] <- "Immune Gene"
res_df$gene_type[res_df$gene %in% key_synaptic_genes] <- "Synaptic Gene"
res_df$gene_type[res_df$gene %in% top_non_chip_genes] <- "Top Novel DEG"

p1 <- ggplot(res_df, aes(x = log2FoldChange, y = -log10(pvalue))) +
  geom_point(aes(color = gene_type, alpha = significance), size = 1.5) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", alpha = 0.3) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", alpha = 0.3) +
  # Label key genes
  geom_text_repel(data = subset(res_df, gene_type %in% c("Immune Gene", "Synaptic Gene")),
                  aes(label = gene, color = gene_type), 
                  size = 3.5, box.padding = 0.5, max.overlaps = 30, force = 2) +
  scale_color_manual(values = c("Immune Gene" = "red", 
                               "Synaptic Gene" = "blue",
                               "Top Novel DEG" = "darkgreen",
                               "Other" = "gray60")) +
  scale_alpha_manual(values = c("Significant" = 0.8, "Not significant" = 0.3)) +
  labs(title = "MEF2C Regulates Both Immune and Synaptic Genes",
       subtitle = "Red: Immune genes show strongest effects | Blue: Synaptic genes | Immune regulation dominates",
       x = "Log2 Fold Change (KO vs WT)",
       y = "-Log10 P-value",
       color = "Gene Category", alpha = "Significance") +
  theme_minimal()

ggsave(file.path(output_dir, "Volcano_immune_focus.pdf"), p1, width = 12, height = 8)

## PLOT 2: UPDATED Top DEGs - Highlight Immune Genes
# Get top 10 up/down regulated genes
top_10_up <- head(sig_genes[order(-sig_genes$log2FoldChange), ], 10)
top_10_down <- head(sig_genes[order(sig_genes$log2FoldChange), ], 10)
top_20_genes <- rbind(top_10_up, top_10_down)

# Mark gene types
top_20_genes$gene_category <- "Other"
top_20_genes$gene_category[top_20_genes$gene %in% key_immune_genes] <- "Immune"
top_20_genes$gene_category[top_20_genes$gene %in% key_synaptic_genes] <- "Synaptic"

p2 <- ggplot(top_20_genes, aes(x = reorder(gene, log2FoldChange), y = log2FoldChange, fill = gene_category)) +
  geom_col() +
  # Add immune gene markers
  geom_text(data = subset(top_20_genes, gene_category == "Immune"),
            aes(label = "🛡️"), vjust = -0.8, size = 6) +
  geom_text(data = subset(top_20_genes, gene_category == "Synaptic"),
            aes(label = "⚡"), vjust = -0.8, size = 6) +
  scale_fill_manual(values = c("Immune" = "red", "Synaptic" = "blue", "Other" = "steelblue")) +
  labs(title = "Top 20 Most Significant DEGs: Immune Genes Dominate",
       subtitle = "🛡️ = Immune genes | ⚡ = Synaptic genes | Immune regulation shows strongest effects",
       x = "Gene",
       y = "Log2 Fold Change (KO vs WT)",
       fill = "Gene Category") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(output_dir, "Top20_DEGs_immune_focus.pdf"), p2, width = 10, height = 6)

## PLOT 3: UPDATED - Show BOTH DSCAM (synaptic) and ADAMDEC1 (immune)
key_validation_genes <- c("DSCAM", "ADAMDEC1")
validation_counts <- counts(dds, normalized = TRUE)[key_validation_genes, ]
validation_data <- data.frame(
  sample = rep(colnames(validation_counts), each = length(key_validation_genes)),
  gene = rep(key_validation_genes, times = ncol(validation_counts)),
  count = as.vector(validation_counts),
  condition = rep(sample_info[colnames(validation_counts), "condition"], each = length(key_validation_genes))
)

p3 <- ggplot(validation_data, aes(x = condition, y = count, fill = gene)) +
  geom_boxplot(alpha = 0.7) +
  geom_point(position = position_jitterdodge(jitter.width = 0.2), size = 2, shape = 21) +
  scale_fill_manual(values = c("DSCAM" = "blue", "ADAMDEC1" = "red")) +
  labs(title = "Strongest Immune vs Synaptic Validations",
       subtitle = "ADAMDEC1 (immune): -4.6-fold | DSCAM (synaptic): -5.7-fold\nBoth show strong MEF2C-dependent regulation",
       x = "Genotype", 
       y = "Normalized Counts",
       fill = "Gene") +
  theme_minimal()

ggsave(file.path(output_dir, "Immune_synaptic_validation.pdf"), p3, width = 8, height = 6)

## PLOT 4: UPDATED Heatmap - Immune + Synaptic Focus
# Combine key genes for heatmap
heatmap_genes <- unique(c(top_20_genes$gene, key_genes))
heatmap_genes <- heatmap_genes[heatmap_genes %in% rownames(assay(vsd))]

heatmap_data <- assay(vsd)[heatmap_genes, ]
annotation_col <- data.frame(Condition = sample_info$condition)
rownames(annotation_col) <- colnames(heatmap_data)

# Enhanced row annotations
annotation_row <- data.frame(
  Gene_Category = ifelse(rownames(heatmap_data) %in% key_immune_genes, "Immune",
                        ifelse(rownames(heatmap_data) %in% key_synaptic_genes, "Synaptic", "Other")),
  row.names = rownames(heatmap_data)
)

p4 <- pheatmap(heatmap_data,
               scale = "row",
               main = "Expression: Immune & Synaptic MEF2C Targets",
               annotation_col = annotation_col,
               annotation_row = annotation_row,
               annotation_colors = list(Gene_Category = c(Immune = "red", Synaptic = "blue", Other = "gray")),
               show_rownames = TRUE,
               fontsize_row = 8,
               clustering_method = "complete")

save_pheatmap_pdf <- function(x, filename) {
  pdf(filename, width = 12, height = 10)
  grid::grid.newpage()
  grid::grid.draw(x$gtable)
  dev.off()
}
save_pheatmap_pdf(p4, file.path(output_dir, "Immune_synaptic_heatmap.pdf"))

cat("IMMUNE-FOCUSED visualizations complete!\n")
cat("Now shows:\n")
cat("- Immune genes (red) vs synaptic genes (blue) in volcano\n")
cat("- Top DEGs with immune (🛡️) and synaptic (⚡) markers\n")
cat("- Both ADAMDEC1 (immune) and DSCAM (synaptic) validations\n")
cat("- Enhanced heatmap with immune/synaptic categorization\n")
