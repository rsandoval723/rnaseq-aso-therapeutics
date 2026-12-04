#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tximport)
  library(DESeq2)
  library(tidyverse)
  library(pheatmap)
  library(ggrepel)
})

# 1. Load sample metadata
samples <- read_csv("data/samples.csv", show_col_types = FALSE)
samples$condition <- factor(samples$condition, levels = c("Control", "Tofersen"))

files <- file.path("results/quants", paste0(samples$sample_id, "_quant"), "quant.sf")
names(files) <- samples$sample_id
stopifnot(all(file.exists(files)))

# 2. Load transcript-to-gene symbol map
message("Loading transcript-to-gene map...")
tx_df <- read_csv("reference/tx2gene.csv", show_col_types = FALSE) %>%
  distinct() %>%
  filter(!is.na(transcript_id), !is.na(gene_name))

# 3. Summarize Salmon transcript counts to gene level
message("Importing Salmon quantifications with tximport...")
txi <- tximport(files, type = "salmon", tx2gene = tx_df, ignoreTxVersion = FALSE)

# 4. Run DESeq2 differential expression (Tofersen vs Control)
message("Running DESeq2...")
dds <- DESeqDataSetFromTximport(txi, colData = samples, design = ~ condition)
dds <- dds[rowSums(counts(dds)) >= 10, ]
dds <- DESeq(dds)

res <- results(dds, contrast = c("condition", "Tofersen", "Control"))
res_df <- as.data.frame(res) %>%
  rownames_to_column("gene_symbol") %>%
  arrange(padj)

write_csv(res_df, "results/deseq2/tofersen_vs_control_deg.csv")

# Print positive control target check (SOD1)
sod1_res <- res_df %>% filter(gene_symbol == "SOD1")
message("\n--- Positive Control On-Target Check (SOD1) ---")
print(sod1_res)

# 5. Plot 1: PCA Plot (VST-normalized counts)
vsd <- vst(dds, blind = FALSE)
pca_data <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
percentVar <- round(100 * attr(pca_data, "percentVar"))

p_pca <- ggplot(pca_data, aes(PC1, PC2, color = condition, label = name)) +
  geom_point(size = 4) +
  geom_text_repel(vjust = -1, size = 3.5, show.legend = FALSE) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle("PCA: Tofersen ASO vs. Untreated Control") +
  theme_bw(base_size = 13) +
  scale_color_manual(values = c("Control" = "#2b5c8f", "Tofersen" = "#d95f02"))

ggsave("results/deseq2/PCA_plot.png", p_pca, width = 7, height = 5, dpi = 300)

# 6. Plot 2: Volcano Plot highlighting SOD1 & top DEGs
volc_df <- res_df %>%
  filter(!is.na(padj)) %>%
  mutate(
    significance = case_when(
      padj < 0.05 & log2FoldChange <= -1 ~ "Downregulated (padj < 0.05, LFC <= -1)",
      padj < 0.05 & log2FoldChange >= 1  ~ "Upregulated (padj < 0.05, LFC >= 1)",
      TRUE ~ "Not Significant"
    ),
    label = ifelse(gene_symbol == "SOD1" | row_number() <= 10, gene_symbol, "")
  )

p_volc <- ggplot(volc_df, aes(x = log2FoldChange, y = -log10(padj), color = significance, label = label)) +
  geom_point(alpha = 0.7, size = 1.8) +
  geom_text_repel(max.overlaps = 15, size = 3.5, fontface = "bold", show.legend = FALSE) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey50") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
  scale_color_manual(values = c(
    "Downregulated (padj < 0.05, LFC <= -1)" = "#1f78b4",
    "Upregulated (padj < 0.05, LFC >= 1)" = "#e31a1c",
    "Not Significant" = "grey75"
  )) +
  labs(
    title = "Transcriptome-Wide Response to Tofersen ASO Treatment",
    subtitle = "Human iPSC-Derived Neurons (GSE297948, 2M Paired-End Reads/Sample)",
    x = "Log2 Fold Change (Tofersen / Control)",
    y = "-Log10 Adjusted P-Value (FDR)",
    color = NULL
  ) +
  theme_bw(base_size = 13) +
  theme(legend.position = "bottom")

ggsave("results/deseq2/Volcano_plot.png", p_volc, width = 8, height = 6, dpi = 300)

# 7. Plot 3: Heatmap of Top 25 Differentially Expressed Genes
top_genes <- head(volc_df$gene_symbol, 25)
mat <- assay(vsd)[top_genes, ]
mat_scaled <- t(scale(t(mat)))
annot_col <- data.frame(Condition = samples$condition, row.names = samples$sample_id)

png("results/deseq2/Top_DEGs_Heatmap.png", width = 2200, height = 2400, res = 300)
pheatmap(
  mat_scaled,
  annotation_col = annot_col,
  cluster_cols = TRUE,
  cluster_rows = TRUE,
  main = "Top 25 Differentially Expressed Genes (Z-Score VST)",
  fontsize_row = 10
)
dev.off()

message("\nAnalysis complete! Outputs saved in results/deseq2/")
