#!/usr/bin/env Rscript
library(DESeq2)
library(tidyverse)
library(pheatmap)
library(ggrepel)
library(RColorBrewer)

base_dir <- "~/pheonix/MEF2C_RNAseq"

# 🆕 NEW FOLDER FOR CORRECTED VISUALIZATIONS
output_dir <- file.path(base_dir, "results/visualization_hisat2_CORRECTED")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

cat("=== CREATING CORRECTED VISUALIZATIONS WITH VALID STATISTICS ===\n")

# 1. LOAD CORRECTED DESeq2 RESULTS
res_df <- read.csv(
  file.path(base_dir, "results/differential_expression_hisat2/MEF2C_KO_vs_WT_full_results_HISAT2.csv"),
  stringsAsFactors = FALSE
)
res_df$gene <- gsub('"', '', res_df$gene)

# 2. 🆕 SMART COUNT MATRIX READING (FIXED!)
count_file <- file.path(base_dir, "data/counts/gene_counts_hisat2.txt")
count_data <- read.delim(count_file, skip = 1, row.names = 1, check.names = FALSE)

# 🆕 AUTOMATICALLY DETECT SAMPLE COLUMNS (like in our fixed DESeq2 script)
sample_cols <- grep("\\.bam$", colnames(count_data))
cat("Using sample columns:", paste(sample_cols, collapse=", "), "\n")

count_matrix <- count_data[, sample_cols]
count_matrix <- as.matrix(count_matrix)
count_matrix <- apply(count_matrix, 2, as.numeric)

# 🆕 CLEAN SAMPLE NAMES
clean_names <- c("KO1", "KO2", "KO3", "KO4", "WT1", "WT2", "WT3", "WT4")
colnames(count_matrix) <- clean_names

# 3. CREATE SAMPLE INFO
sample_info <- data.frame(
  condition = factor(rep(c("KO", "WT"), each = 4), levels = c("WT", "KO")),
  row.names = clean_names
)

# 4. 🆕 CREATE DESeq2 OBJECT FOR VISUALIZATION ONLY
dds_viz <- DESeqDataSetFromMatrix(
  countData = count_matrix, 
  colData = sample_info, 
  design = ~ condition
)
dds_viz <- estimateSizeFactors(dds_viz)
vsd <- vst(dds_viz, blind = FALSE)

# 5. GET SIGNIFICANT GENES FROM CORRECTED RESULTS
sig_genes <- res_df %>% 
  filter(padj < 0.05 & !is.na(padj)) %>% 
  arrange(padj)

cat("Visualizing", nrow(sig_genes), "significant genes\n")

# 6. VOLCANO PLOT (CORRECTED)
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
    title = "MEF2C KO vs WT Microglia - CORRECTED Differential Expression",
    subtitle = paste(nrow(sig_genes), "significant genes (FDR < 0.05) | STATISTICALLY VALID"),
    x = "Log2 Fold Change (KO vs WT)", 
    y = "-Log10 Adjusted P-value",
    color = "Significance"
  ) +
  theme_minimal()

ggsave(file.path(output_dir, "volcano_CORRECTED.pdf"), p1, width = 12, height = 8)

# 7. TOP DEGS BAR PLOT (CORRECTED)
top_20 <- head(sig_genes, 20)
p2 <- ggplot(top_20, aes(x = reorder(gene, log2FoldChange), y = log2FoldChange, 
                         fill = ifelse(log2FoldChange > 0, "Up in KO", "Down in KO"))) +
  geom_col() +
  coord_flip() +
  scale_fill_manual(values = c("Up in KO" = "red", "Down in KO" = "blue")) +
  labs(
    title = "Top 20 Most Significant DEGs - CORRECTED",
    subtitle = "HISAT2 alignment | STATISTICALLY VALID RESULTS",
    x = "Gene", 
    y = "Log2 Fold Change (KO vs WT)",
    fill = "Regulation"
  ) +
  theme_minimal()

ggsave(file.path(output_dir, "top_degs_CORRECTED.pdf"), p2, width = 10, height = 8)

# 8. PCA PLOT (should be similar)
pca_data <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
percent_var <- round(100 * attr(pca_data, "percentVar"))

p3 <- ggplot(pca_data, aes(x = PC1, y = PC2, color = condition, label = name)) +
  geom_point(size = 4) +
  geom_text_repel(size = 3, box.padding = 0.5) +
  stat_ellipse(level = 0.8, linetype = 2) +
  scale_color_manual(values = c("WT" = "blue", "KO" = "red")) +
  labs(
    title = "PCA: MEF2C KO vs WT Microglia - CORRECTED",
    subtitle = "Variance-stabilized counts | STATISTICALLY VALID",
    x = sprintf("PC1: %d%% variance", percent_var[1]),
    y = sprintf("PC2: %d%% variance", percent_var[2]),
    color = "Genotype"
  ) +
  theme_minimal()

ggsave(file.path(output_dir, "pca_CORRECTED.pdf"), p3, width = 8, height = 6)

# Continue with other plots...

cat("🎉 CORRECTED visualizations created in:", output_dir, "\n")
cat("📁 All files labeled with '_CORRECTED' for identification\n")
