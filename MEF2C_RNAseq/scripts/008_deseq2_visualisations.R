#!/usr/bin/env Rscript

# Meaningful visualizations for MEF2C RNA-seq project
# Each plot answers a specific biological question
library(DESeq2)
library(tidyverse)
library(pheatmap)
library(ggrepel)

# Set paths
base_dir <- "~/pheonix/MEF2C_RNAseq"
output_dir <- file.path(base_dir, "results/visualization")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Load DESeq2 results and object
count_file <- file.path(base_dir, "data/counts/gene_counts.txt")
deseq_results <- file.path(base_dir, "results/differential_expression/MEF2C_KO_vs_WT_full_results.csv")

# Read count data and recreate DESeq2 object for transformations
count_data <- read.delim(count_file, skip = 1, row.names = 1, check.names = FALSE)
count_matrix <- count_data[, 6:13]
colnames(count_matrix) <- c("SRR29487748", "SRR29487749", "SRR29487750", "SRR29487754",
                           "SRR29487762", "SRR29487763", "SRR29487766", "SRR29487768")

sample_info <- data.frame(
  sample = colnames(count_matrix),
  condition = ifelse(grepl("SRR294877(62|63|66|68)", colnames(count_matrix)), "WT", "KO"),
  row.names = colnames(count_matrix)
)

dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = sample_info,
  design = ~ condition
)

# Run DESeq2 quickly (should be fast since we already have results)
dds <- DESeq(dds, quiet = TRUE)

# Load results
res_df <- read.csv(deseq_results)

cat("Creating meaningful visualizations...\n")

## PLOT 1: PCA - "Do WT and KO microglia have distinct transcriptomes?"
vsd <- vst(dds, blind = FALSE)
pca_data <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
percent_var <- round(100 * attr(pca_data, "percentVar"))

p1 <- ggplot(pca_data, aes(PC1, PC2, color = condition, label = name)) +
  geom_point(size = 4) +
  geom_text_repel(size = 3, max.overlaps = 10) +
  scale_color_manual(values = c("WT" = "blue", "KO" = "red")) +
  labs(title = "PCA: WT vs KO Microglia Transcriptomes",
       subtitle = "Answers: Do genotypes separate? Any outliers?",
       x = paste0("PC1: ", percent_var[1], "% variance"),
       y = paste0("PC2: ", percent_var[2], "% variance")) +
  theme_minimal()

ggsave(file.path(output_dir, "PCA_WT_vs_KO.pdf"), p1, width = 8, height = 6)

## PLOT 2: Volcano - "Which genes are most affected by MEF2C loss?"
# Highlight key ChIP-seq targets
key_genes <- c("DSCAM", "ANK3", "NRXN1", "ARID1B", "CACNB2", "SH3GL2", "NLGN1")

p2 <- ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj))) +
  geom_point(aes(color = ifelse(padj < 0.05, "Significant", "Not significant")), 
             alpha = 0.6, size = 1) +
  geom_point(data = subset(res_df, gene %in% key_genes), 
             color = "red", size = 3, shape = 18) +
  geom_text_repel(data = subset(res_df, gene %in% key_genes),
                  aes(label = gene), color = "red", size = 4,
                  box.padding = 0.5, max.overlaps = 20) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", alpha = 0.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", alpha = 0.5) +
  scale_color_manual(values = c("Significant" = "black", "Not significant" = "gray")) +
  labs(title = "Volcano Plot: MEF2C KO vs WT",
       subtitle = "Red diamonds: ChIP-seq targets. DSCAM shows strongest effect",
       x = "Log2 Fold Change (KO vs WT)",
       y = "-Log10 Adjusted P-value",
       color = "Significance") +
  theme_minimal()

ggsave(file.path(output_dir, "Volcano_plot_ChIPseq_targets.pdf"), p2, width = 10, height = 8)

## PLOT 3: Sample Distance - "How similar are replicates within groups?"
sample_dists <- dist(t(assay(vsd)))
sample_dist_matrix <- as.matrix(sample_dists)

p3 <- pheatmap(sample_dist_matrix,
               clustering_distance_rows = sample_dists,
               clustering_distance_cols = sample_dists,
               main = "Sample Distance Matrix\nAnswers: Good replicate consistency?",
               annotation_col = data.frame(Condition = sample_info$condition,
                                         row.names = rownames(sample_info)),
               fontsize = 10)

save_pheatmap_pdf <- function(x, filename) {
  pdf(filename, width = 8, height = 6)
  grid::grid.newpage()
  grid::grid.draw(x$gtable)
  dev.off()
}
save_pheatmap_pdf(p3, file.path(output_dir, "Sample_distance_heatmap.pdf"))

## PLOT 4: DSCAM Expression - "Is DSCAM consistently downregulated in all KO samples?"
dscam_counts <- counts(dds, normalized = TRUE)["DSCAM", ]
dscam_data <- data.frame(
  sample = names(dscam_counts),
  count = dscam_counts,
  condition = sample_info[names(dscam_counts), "condition"]
)

p4 <- ggplot(dscam_data, aes(x = condition, y = count, fill = condition)) +
  geom_boxplot(alpha = 0.7) +
  geom_point(position = position_jitter(width = 0.2), size = 2) +
  scale_fill_manual(values = c("WT" = "blue", "KO" = "red")) +
  labs(title = "DSCAM Expression: Strong Downregulation in KO",
       subtitle = "Validates ChIP-seq binding + functional regulation",
       x = "Genotype",
       y = "Normalized Counts") +
  theme_minimal()

ggsave(file.path(output_dir, "DSCAM_expression.pdf"), p4, width = 6, height = 6)

## PLOT 5: Top DEGs Heatmap - "What are the strongest expression patterns?"
# Get top 20 most significant DEGs
top_genes <- res_df[res_df$padj < 0.05 & !is.na(res_df$padj), ]
top_genes <- top_genes[order(top_genes$padj), ][1:20, ]

top_counts <- assay(vsd)[top_genes$gene, ]
annotation_col <- data.frame(Condition = sample_info$condition)
rownames(annotation_col) <- colnames(top_counts)

p5 <- pheatmap(top_counts,
               scale = "row",
               main = "Top 20 Most Significant DEGs\nAnswers: Consistent patterns within groups?",
               annotation_col = annotation_col,
               show_rownames = TRUE,
               fontsize_row = 8,
               clustering_method = "complete")

save_pheatmap_pdf(p5, file.path(output_dir, "Top_DEGs_heatmap.pdf"))

cat("Visualizations complete. Files saved to:", output_dir, "\n")
cat("Each plot answers specific biological questions about your data.\n")
