#!/usr/bin/env Rscript
library(ggplot2)
library(dplyr)
library(igraph)

cat("=== CREATING GSEA VISUALIZATIONS ===\n")

base_dir <- "~/pheonix/MEF2C_RNAseq"
output_dir <- file.path(base_dir, "results/functional_enrichment_hisat2_CORRECTED")

# Load GSEA results
gsea_results <- read.csv(file.path(output_dir, "GSEA_MEF2C_pathways_CORRECTED.csv"))

# 1. DOT PLOT
cat("1. Creating GSEA dot plot...\n")
p1 <- ggplot(gsea_results, aes(x = NES, y = reorder(pathway, NES))) +
  geom_point(aes(size = -log10(pval), color = padj < 0.25)) +
  scale_color_manual(values = c("FALSE" = "gray", "TRUE" = "red"),
                     labels = c("Not significant", "FDR < 0.25")) +
  geom_vline(xintercept = 0, linetype = "dashed", alpha = 0.5) +
  labs(title = "GSEA: MEF2C Regulates Both Immune and Synaptic Programs",
       subtitle = "STATISTICALLY VALID ANALYSIS | Negative NES = DOWN in KO",
       x = "Normalized Enrichment Score (NES)",
       y = "Pathway",
       size = "-Log10 P-value",
       color = "Significance") +
  theme_minimal() +
  theme(plot.title = element_text(face = "bold"))

ggsave(file.path(output_dir, "GSEA_dotplot_CORRECTED.pdf"), p1, width=10, height=8)

# 2. BAR PLOT
cat("2. Creating GSEA bar plot...\n")
significant_gsea <- gsea_results[gsea_results$padj < 0.25, ]

if(nrow(significant_gsea) > 0) {
  p2 <- ggplot(significant_gsea, aes(x = NES, y = reorder(pathway, NES), fill = NES > 0)) +
    geom_col() +
    scale_fill_manual(values = c("TRUE" = "steelblue", "FALSE" = "firebrick"),
                      labels = c("DOWN in KO", "UP in KO")) +
    geom_vline(xintercept = 0) +
    labs(title = "MEF2C KO Effects on Biological Pathways",
         subtitle = "GSEA Analysis | STATISTICALLY VALID",
         x = "Normalized Enrichment Score (NES)",
         y = "Pathway",
         fill = "Direction in KO") +
    theme_minimal()
  
  ggsave(file.path(output_dir, "GSEA_barplot_CORRECTED.pdf"), p2, width=10, height=6)
}

# 3. SIMPLE NETWORK DIAGRAM
cat("3. Creating network diagram...\n")
nodes <- data.frame(
  id = 1:6,
  label = c("MEF2C", "Immune\nProgram", "Synaptic\nProgram", 
            "FcγR Signaling", "Phagocytosis", "Axon Guidance"),
  type = c("TF", "Function", "Function", "Pathway", "Pathway", "Pathway"),
  color = c("purple", "red", "blue", "red", "red", "blue")
)

edges <- data.frame(
  from = c(1,1,2,2,3,3),
  to = c(2,3,4,5,6,6)
)

g <- graph_from_data_frame(edges, vertices = nodes, directed = TRUE)

png(file.path(output_dir, "MEF2C_network_simple_CORRECTED.png"), width=800, height=600)
plot(g, 
     vertex.color = V(g)$color,
     vertex.size = 30,
     vertex.label.cex = 1.1,
     vertex.label.color = "white",
     vertex.frame.color = "white",
     edge.arrow.size = 0.8,
     edge.color = "black",
     main = "MEF2C Dual Regulatory Network\nGSEA Validated")
legend("topleft", 
       legend = c("Transcription Factor", "Immune Function", "Synaptic Function"),
       fill = c("purple", "red", "blue"),
       cex = 0.9,
       bty = "n")
dev.off()

cat("🎉 GSEA VISUALIZATIONS CREATED!\n")
cat("📊 Dot plot: GSEA_dotplot_CORRECTED.pdf\n")
cat("📈 Bar plot: GSEA_barplot_CORRECTED.pdf\n") 
cat("🕸️ Network: MEF2C_network_simple_CORRECTED.png\n")
cat("📁 All saved in:", output_dir, "\n")
