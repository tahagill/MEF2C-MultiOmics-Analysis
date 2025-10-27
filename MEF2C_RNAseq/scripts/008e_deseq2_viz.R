#!/usr/bin/env Rscript

# FIXED: ADDED MISSING PACKAGE
library(DESeq2)
library(tidyverse)
library(pheatmap)
library(ggrepel)
library(RColorBrewer)  # ADDED THIS

base_dir <- "~/pheonix/MEF2C_RNAseq"
output_dir <- file.path(base_dir, "results/visualization_hisat2")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# 1. LOAD DESeq2 RESULTS
res_df <- read.csv(
  file.path(base_dir, "results/differential_expression_hisat2/MEF2C_KO_vs_WT_full_results_HISAT2.csv"),
  stringsAsFactors = FALSE
)
res_df$gene <- gsub('"', '', res_df$gene)

# 2. PROPERLY READ COUNT FILE
count_file <- file.path(base_dir, "data/counts/gene_counts_hisat2.txt")

count_matrix <- read.delim(
  count_file,
  skip = 2,
  row.names = 1,
  check.names = FALSE,
  colClasses = c("character", rep("NULL", 5), rep("character", 8))
)

count_matrix <- as.matrix(count_matrix)
count_matrix <- apply(count_matrix, 2, as.numeric)
rownames(count_matrix) <- read.delim(
  count_file,
  skip = 2,
  check.names = FALSE,
  colClasses = c("character", rep("NULL", 13))
)[,1]

sample_names <- c("KO1", "KO2", "KO3", "KO4", "WT1", "WT2", "WT3", "WT4")
colnames(count_matrix) <- sample_names

# 3. CREATE SAMPLE INFO
sample_info <- data.frame(
  condition = factor(c("KO", "KO", "KO", "KO", "WT", "WT", "WT", "WT"), levels = c("WT", "KO")),
  row.names = sample_names
)

# 4. CREATE DESeq2 OBJECT
dds <- DESeqDataSetFromMatrix(
  countData = count_matrix, 
  colData = sample_info, 
  design = ~ condition
)
dds <- estimateSizeFactors(dds)
vsd <- vst(dds, blind = FALSE)

# 5. GET SIGNIFICANT GENES
sig_genes <- res_df %>% 
  filter(padj < 0.05 & !is.na(padj)) %>% 
  arrange(padj)

# 6. VOLCANO PLOT
top_immune <- sig_genes %>% 
  filter(grepl("ADAMDEC1|PIGR|CARD11|FCGR|CXCR|LY", gene)) %>%
  head(8)

top_synaptic <- sig_genes %>% 
  filter(grepl("DSCAM|KCNQ|ANK|NRXN|SYN|GRIN", gene)) %>%
  head(7)

genes_to_label <- unique(c(top_immune$gene, top_synaptic$gene))

p1 <- ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj))) +
  geom_point(aes(color = ifelse(padj < 0.05 & !is.na(padj), "Significant (FDR < 0.05)", "Not significant")), 
             alpha = 0.7, size = 1.5) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", alpha = 0.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", alpha = 0.5) +
  geom_text_repel(
    data = subset(res_df, gene %in% genes_to_label & !is.na(padj)),
    aes(label = gene), 
    size = 3, 
    max.overlaps = 25
  ) +
  scale_color_manual(values = c("Significant (FDR < 0.05)" = "red", "Not significant" = "gray60")) +
  labs(
    title = "MEF2C KO vs WT Microglia - Differential Expression",
    subtitle = paste(nrow(sig_genes), "significant genes (FDR < 0.05)"),
    x = "Log2 Fold Change (KO vs WT)", 
    y = "-Log10 Adjusted P-value",
    color = "Significance"
  ) +
  theme_minimal()

ggsave(file.path(output_dir, "volcano_hisat2.pdf"), p1, width = 12, height = 8)

# 7. TOP DEGS BAR PLOT
top_20 <- head(sig_genes, 20)
p2 <- ggplot(top_20, aes(x = reorder(gene, log2FoldChange), y = log2FoldChange, 
                         fill = ifelse(log2FoldChange > 0, "Up in KO", "Down in KO"))) +
  geom_col() +
  coord_flip() +
  scale_fill_manual(values = c("Up in KO" = "red", "Down in KO" = "blue")) +
  labs(
    title = "Top 20 Most Significant DEGs in MEF2C KO Microglia",
    subtitle = "HISAT2 alignment | FDR < 0.05",
    x = "Gene", 
    y = "Log2 Fold Change (KO vs WT)",
    fill = "Regulation"
  ) +
  theme_minimal()

ggsave(file.path(output_dir, "top_degs_hisat2.pdf"), p2, width = 10, height = 8)

# 8. PCA PLOT
pca_data <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
percent_var <- round(100 * attr(pca_data, "percentVar"))

p3 <- ggplot(pca_data, aes(x = PC1, y = PC2, color = condition, label = name)) +
  geom_point(size = 4) +
  geom_text_repel(size = 3, box.padding = 0.5) +
  stat_ellipse(level = 0.8, linetype = 2) +
  scale_color_manual(values = c("WT" = "blue", "KO" = "red")) +
  labs(
    title = "PCA: MEF2C KO vs WT Microglia",
    subtitle = "HISAT2 alignment | Variance-stabilized counts",
    x = sprintf("PC1: %d%% variance", percent_var[1]),
    y = sprintf("PC2: %d%% variance", percent_var[2]),
    color = "Genotype"
  ) +
  theme_minimal()

ggsave(file.path(output_dir, "pca_hisat2.pdf"), p3, width = 8, height = 6)

# 9. SAMPLE DISTANCE HEATMAP
sample_dists <- dist(t(assay(vsd)))
sample_dist_matrix <- as.matrix(sample_dists)

p4 <- pheatmap(
  sample_dist_matrix,
  clustering_distance_rows = sample_dists,
  clustering_distance_cols = sample_dists,
  main = "Sample-to-Sample Distances\nMEF2C KO vs WT Microglia",
  annotation_col = data.frame(
    Condition = sample_info$condition, 
    row.names = rownames(sample_dist_matrix)
  ),
  annotation_colors = list(Condition = c(WT = "blue", KO = "red")),
  color = colorRampPalette(c("white", "blue"))(100),
  fontsize = 10
)

save_pheatmap_pdf <- function(x, filename) {
  pdf(filename, width = 8, height = 6)
  grid::grid.newpage()
  grid::grid.draw(x$gtable)
  dev.off()
}
save_pheatmap_pdf(p4, file.path(output_dir, "sample_distances_hisat2.pdf"))

# 10. KEY GENES EXPRESSION PLOT
key_genes <- c("ADAMDEC1", "DSCAM", "PIGR", "KCNQ3", "CARD11", "LY9")
available_genes <- key_genes[key_genes %in% rownames(count_matrix)]

if(length(available_genes) > 0) {
  plot_data <- data.frame()
  for(gene in available_genes) {
    norm_counts <- counts(dds, normalized = TRUE)[gene, ]
    gene_data <- data.frame(
      gene = gene,
      sample = names(norm_counts),
      count = as.numeric(norm_counts),
      condition = sample_info$condition
    )
    plot_data <- rbind(plot_data, gene_data)
  }
  
  sig_labels <- res_df %>% 
    filter(gene %in% available_genes) %>%
    select(gene, padj) %>%
    mutate(
      label = ifelse(padj < 0.001, "***", 
                    ifelse(padj < 0.01, "**",
                          ifelse(padj < 0.05, "*", "")))
    )
  
  plot_data <- plot_data %>% left_join(sig_labels, by = "gene")
  
  p5 <- ggplot(plot_data, aes(x = condition, y = log2(count + 1), fill = condition)) +
    geom_boxplot(alpha = 0.7) +
    geom_point(position = position_jitter(width = 0.2), size = 2, shape = 21) +
    geom_text(aes(label = label, y = max(log2(count + 1)) * 1.05), 
              position = position_dodge(width = 0.8), size = 5, check_overlap = TRUE) +
    facet_wrap(~gene, scales = "free_y", nrow = 2) +
    scale_fill_manual(values = c("WT" = "blue", "KO" = "red")) +
    labs(
      title = "Key MEF2C-Regulated Genes in Microglia",
      subtitle = "HISAT2 validation | *p<0.05, **p<0.01, ***p<0.001",
      x = "Genotype", 
      y = "Log2(Normalized Counts + 1)"
    ) +
    theme_minimal() +
    theme(legend.position = "none")
  
  ggsave(file.path(output_dir, "key_genes_expression_hisat2.pdf"), p5, width = 12, height = 8)
}

# 11. HEATMAP OF TOP 40 GENES - FIXED COLOR
top_40_genes <- head(sig_genes$gene, 40)
heatmap_genes <- top_40_genes[top_40_genes %in% rownames(assay(vsd))]

if(length(heatmap_genes) > 5) {
  heatmap_data <- assay(vsd)[heatmap_genes, ]
  
  p6 <- pheatmap(
    heatmap_data,
    scale = "row",
    main = "Top 40 Most Significant DEGs\nMEF2C KO vs WT Microglia",
    annotation_col = data.frame(
      Condition = sample_info$condition, 
      row.names = colnames(heatmap_data)
    ),
    annotation_colors = list(Condition = c(WT = "blue", KO = "red")),
    show_rownames = TRUE,
    fontsize_row = 7,
    fontsize_col = 9,
    color = colorRampPalette(c("blue", "white", "red"))(100)  # SIMPLIFIED COLOR
  )
  
  save_pheatmap_pdf(p6, file.path(output_dir, "heatmap_top40_hisat2.pdf"))
}

cat("SUCCESS: All visualizations created in", output_dir, "\n")
