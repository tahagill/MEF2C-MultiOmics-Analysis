#!/usr/bin/env Rscript

# FIXED: Comprehensive Pathway Analysis with ReactomePA check
library(clusterProfiler)
library(org.Hs.eg.db)
library(tidyverse)
library(enrichplot)
library(DOSE)

# Check if ReactomePA is available
reactome_available <- require("ReactomePA", quietly = TRUE)
if(reactome_available) {
  cat("✅ ReactomePA package available\n")
} else {
  cat("⚠️  ReactomePA not available - skipping Reactome analysis\n")
}

# Set paths
base_dir <- "~/pheonix/MEF2C_RNAseq"
output_dir <- file.path(base_dir, "results/functional_enrichment_hisat2")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Load DEG results
rnaseq_file <- file.path(base_dir, "results/differential_expression_hisat2/MEF2C_KO_vs_WT_full_results_HISAT2.csv")
rnaseq_data <- read.csv(rnaseq_file, stringsAsFactors = FALSE)
rnaseq_data$gene <- gsub('"', '', rnaseq_data$gene)

cat("Running comprehensive pathway analysis on HISAT2 DEGs...\n")

# Get significant DEGs
deg_genes <- rnaseq_data$gene[rnaseq_data$padj < 0.05 & !is.na(rnaseq_data$padj)]
deg_genes <- deg_genes[!is.na(deg_genes)]

cat("HISAT2 DEGs for pathway analysis:", length(deg_genes), "genes\n")

# Convert gene symbols to ENTREZ IDs
gene_df <- bitr(deg_genes, fromType = "SYMBOL", 
                toType = "ENTREZID", 
                OrgDb = org.Hs.eg.db)

entrez_genes <- gene_df$ENTREZID

cat("Successfully converted to ENTREZ IDs:", length(entrez_genes), "genes\n")

## 1. GENE ONTOLOGY (GO) ENRICHMENT ANALYSIS
cat("\n=== RUNNING GO ENRICHMENT ===\n")

go_bp <- enrichGO(gene = entrez_genes,
                  OrgDb = org.Hs.eg.db,
                  keyType = "ENTREZID",
                  ont = "BP",
                  pvalueCutoff = 0.05,
                  pAdjustMethod = "BH",
                  qvalueCutoff = 0.2,
                  readable = TRUE)

go_mf <- enrichGO(gene = entrez_genes,
                  OrgDb = org.Hs.eg.db,
                  keyType = "ENTREZID", 
                  ont = "MF",
                  pvalueCutoff = 0.05,
                  pAdjustMethod = "BH", 
                  qvalueCutoff = 0.2,
                  readable = TRUE)

go_cc <- enrichGO(gene = entrez_genes,
                  OrgDb = org.Hs.eg.db,
                  keyType = "ENTREZID",
                  ont = "CC", 
                  pvalueCutoff = 0.05,
                  pAdjustMethod = "BH",
                  qvalueCutoff = 0.2,
                  readable = TRUE)

## 2. KEGG PATHWAY ENRICHMENT
cat("=== RUNNING KEGG ENRICHMENT ===\n")

kegg_enrich <- enrichKEGG(gene = entrez_genes,
                          organism = 'hsa',
                          pvalueCutoff = 0.05,
                          pAdjustMethod = "BH",
                          qvalueCutoff = 0.2)

if (!is.null(kegg_enrich)) {
  kegg_enrich <- setReadable(kegg_enrich, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
}

## 3. REACTOME PATHWAY ANALYSIS (Conditional)
reactome_enrich <- NULL
if(reactome_available) {
  cat("=== RUNNING REACTOME ENRICHMENT ===\n")
  reactome_enrich <- ReactomePA::enrichPathway(gene = entrez_genes,
                                               organism = "human",
                                               pvalueCutoff = 0.05,
                                               pAdjustMethod = "BH",
                                               qvalueCutoff = 0.2,
                                               readable = TRUE)
} else {
  cat("=== SKIPPING REACTOME ENRICHMENT ===\n")
}

## 4. DISEASE ONTOLOGY ENRICHMENT
cat("=== RUNNING DISEASE ONTOLOGY ENRICHMENT ===\n")

do_enrich <- enrichDO(gene = entrez_genes,
                      pvalueCutoff = 0.05,
                      pAdjustMethod = "BH", 
                      qvalueCutoff = 0.2,
                      readable = TRUE)

## 5. SAVE RESULTS
cat("=== SAVING RESULTS ===\n")

# Save GO results
if (!is.null(go_bp) && nrow(go_bp) > 0) {
  write.csv(as.data.frame(go_bp), file.path(output_dir, "GO_Biological_Process_HISAT2.csv"), row.names = FALSE)
  cat("GO Biological Process:", nrow(go_bp), "enriched terms\n")
}

if (!is.null(go_mf) && nrow(go_mf) > 0) {
  write.csv(as.data.frame(go_mf), file.path(output_dir, "GO_Molecular_Function_HISAT2.csv"), row.names = FALSE)
  cat("GO Molecular Function:", nrow(go_mf), "enriched terms\n")
}

if (!is.null(go_cc) && nrow(go_cc) > 0) {
  write.csv(as.data.frame(go_cc), file.path(output_dir, "GO_Cellular_Component_HISAT2.csv"), row.names = FALSE)
  cat("GO Cellular Component:", nrow(go_cc), "enriched terms\n")
}

# Save KEGG results
if (!is.null(kegg_enrich) && nrow(kegg_enrich) > 0) {
  write.csv(as.data.frame(kegg_enrich), file.path(output_dir, "KEGG_Pathways_HISAT2.csv"), row.names = FALSE)
  cat("KEGG Pathways:", nrow(kegg_enrich), "enriched pathways\n")
}

# Save Reactome results (if available)
if (!is.null(reactome_enrich) && nrow(reactome_enrich) > 0) {
  write.csv(as.data.frame(reactome_enrich), file.path(output_dir, "Reactome_Pathways_HISAT2.csv"), row.names = FALSE)
  cat("Reactome Pathways:", nrow(reactome_enrich), "enriched pathways\n")
}

# Save Disease Ontology results
if (!is.null(do_enrich) && nrow(do_enrich) > 0) {
  write.csv(as.data.frame(do_enrich), file.path(output_dir, "Disease_Ontology_HISAT2.csv"), row.names = FALSE)
  cat("Disease Ontology:", nrow(do_enrich), "enriched terms\n")
}

## 6. CREATE VISUALIZATIONS
cat("=== CREATING VISUALIZATIONS ===\n")

# GO Dot Plots
if (!is.null(go_bp) && nrow(go_bp) > 0) {
  p1 <- dotplot(go_bp, showCategory=15, title="GO Biological Process - MEF2C KO vs WT (HISAT2)")
  ggsave(file.path(output_dir, "GO_BP_Dotplot_HISAT2.pdf"), p1, width=12, height=8)
}

if (!is.null(go_mf) && nrow(go_mf) > 0) {
  p2 <- dotplot(go_mf, showCategory=15, title="GO Molecular Function - MEF2C KO vs WT (HISAT2)") 
  ggsave(file.path(output_dir, "GO_MF_Dotplot_HISAT2.pdf"), p2, width=12, height=8)
}

if (!is.null(go_cc) && nrow(go_cc) > 0) {
  p3 <- dotplot(go_cc, showCategory=15, title="GO Cellular Component - MEF2C KO vs WT (HISAT2)")
  ggsave(file.path(output_dir, "GO_CC_Dotplot_HISAT2.pdf"), p3, width=12, height=8)
}

# KEGG Dot Plot
if (!is.null(kegg_enrich) && nrow(kegg_enrich) > 0) {
  p4 <- dotplot(kegg_enrich, showCategory=15, title="KEGG Pathways - MEF2C KO vs WT (HISAT2)")
  ggsave(file.path(output_dir, "KEGG_Dotplot_HISAT2.pdf"), p4, width=12, height=8)
}

# Reactome Dot Plot (if available)
if (!is.null(reactome_enrich) && nrow(reactome_enrich) > 0) {
  p5 <- dotplot(reactome_enrich, showCategory=15, title="Reactome Pathways - MEF2C KO vs WT (HISAT2)")
  ggsave(file.path(output_dir, "Reactome_Dotplot_HISAT2.pdf"), p5, width=12, height=8)
}

# Disease Ontology Dot Plot
if (!is.null(do_enrich) && nrow(do_enrich) > 0) {
  p6 <- dotplot(do_enrich, showCategory=15, title="Disease Associations - MEF2C KO vs WT (HISAT2)")
  ggsave(file.path(output_dir, "Disease_Ontology_Dotplot_HISAT2.pdf"), p6, width=12, height=8)
}

# Enhanced Bar Plots
if (!is.null(go_bp) && nrow(go_bp) > 0) {
  go_bp_df <- as.data.frame(go_bp)[1:15, ]
  p7 <- ggplot(go_bp_df, aes(x=-log10(pvalue), y=reorder(Description, -pvalue))) +
    geom_col(aes(fill=Count), alpha=0.8) +
    geom_text(aes(label=Count), hjust=-0.2, size=3) +
    scale_fill_gradient(low="lightblue", high="darkblue") +
    labs(title="Top GO Biological Processes (HISAT2)", 
         subtitle=paste(length(deg_genes), "DEGs analyzed"),
         x="-Log10 P-value", y="Biological Process") +
    theme_minimal() +
    theme(plot.subtitle = element_text(color="gray40"))
  ggsave(file.path(output_dir, "GO_BP_Barplot_HISAT2.pdf"), p7, width=12, height=8)
}

# Summary Statistics
summary_stats <- data.frame(
  Analysis = c("GO Biological Process", "GO Molecular Function", "GO Cellular Component", 
               "KEGG Pathways", "Reactome Pathways", "Disease Ontology"),
  Enriched_Terms = c(
    ifelse(!is.null(go_bp), nrow(go_bp), 0),
    ifelse(!is.null(go_mf), nrow(go_mf), 0), 
    ifelse(!is.null(go_cc), nrow(go_cc), 0),
    ifelse(!is.null(kegg_enrich), nrow(kegg_enrich), 0),
    ifelse(!is.null(reactome_enrich), nrow(reactome_enrich), 0),
    ifelse(!is.null(do_enrich), nrow(do_enrich), 0)
  ),
  Status = c("Completed", "Completed", "Completed", "Completed",
             ifelse(reactome_available, "Completed", "Skipped"), "Completed")
)

write.csv(summary_stats, file.path(output_dir, "Pathway_Analysis_Summary_HISAT2.csv"), row.names=FALSE)

cat("\n=== PATHWAY ANALYSIS COMPLETE ===\n")
cat("Results saved to:", output_dir, "\n")
cat("\nSummary:\n")
print(summary_stats)

# Final message
if(!reactome_available) {
  cat("\n💡 To install ReactomePA for complete analysis:\n")
  cat("   In R: BiocManager::install('ReactomePA')\n")
  cat("   Or via conda: conda install -c bioconda bioconductor-reactomepa\n")
}
