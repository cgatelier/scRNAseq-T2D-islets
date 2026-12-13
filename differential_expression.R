# Part 2B: Differential expression, T2D vs healthy
# Input: seu_annotated.rds

# Load packages
library(Seurat)
library(tidyverse)
library(Matrix)
library(DESeq2)
library(ggrepel)

# Load annotated object
seu <- readRDS("seu_annotated.rds")
Idents(seu) <- "celltype"
table(Idents(seu))

# Cell-type proportions per donor
prop <- seu@meta.data %>%
  dplyr::count(donor, disease, celltype) %>%
  complete(nesting(donor, disease), celltype, fill = list(n = 0)) %>%
  group_by(donor) %>%
  mutate(fraction = n / sum(n))

p <- ggplot(prop, aes(x = celltype, y = fraction, fill = disease)) +
  geom_boxplot() +
  theme_bw()
p
ggsave("celltype_donor_plot.png", p, width = 6, height = 5)

# Cells per donor and cell type
# Delta and PP have too few cells per donor for reliable pseudobulk DE,
# so DE is done for Alpha and Beta only
table(seu$donor, seu$celltype)
write.csv(table(seu$donor, seu$celltype), "cells_per_donor_celltype.csv")

# Check sex balance between groups (possible confounder)
seu@meta.data %>%
  distinct(donor, disease, sex) %>%
  dplyr::count(disease, sex)

# Pseudobulk (sum counts per cell type x donor)
pseudo <- AggregateExpression(seu, assays = "RNA", return.seurat = TRUE,
                              group.by = c("celltype", "donor", "disease"))
pseudo
head(pseudo@meta.data)

# DESeq2 needs whole numbers: round the estimated counts
LayerData(pseudo, assay = "RNA", layer = "counts")[1:5, 1:3]
LayerData(pseudo, assay = "RNA", layer = "counts") <- round(LayerData(pseudo, assay = "RNA", layer = "counts"))

# Functions
# Function: run DESeq2 directly on the pseudobulk of one cell type
run_deseq2 <- function(celltype_name) {
  # 1. Keep only the pseudobulk samples of this cell type
  samples <- colnames(pseudo)[pseudo$celltype == celltype_name]
  counts  <- LayerData(pseudo, assay = "RNA", layer = "counts")[, samples]
  info    <- pseudo@meta.data[samples, ]
  info$disease <- factor(info$disease, levels = c("normal", "type II diabetes mellitus"))
  
  # 2. Remove genes with very low counts (fewer than 10 counts in at least 3 samples)
  counts <- counts[rowSums(counts >= 10) >= 3, ]
  
  # 3. Run DESeq2, then shrink fold changes (lfcShrink) to stabilise
  #    estimates for genes with low or zero counts in one group
  dds <- DESeqDataSetFromMatrix(countData = as.matrix(counts),
                                colData = info,
                                design = ~ disease)
  dds <- DESeq(dds)
  res <- as.data.frame(lfcShrink(dds, coef = 2, type = "normal"))
  
  # 4. Add columns with the same names as before, so plot_volcano still works
  res$gene        <- rownames(res)
  res$avg_log2FC  <- res$log2FoldChange
  res$p_val       <- res$pvalue
  res$p_val_BH    <- res$padj
  res$significant <- res$p_val_BH < 0.05 & abs(res$avg_log2FC) > 1
  res$significant[is.na(res$significant)] <- FALSE
  
  # 5. Sort by p-value, save and return
  res <- res[order(res$p_val), ]
  write.csv(res, paste0("DESeq2_", celltype_name, "_T2D_vs_normal.csv"))
  return(res)
}

# Function: volcano plot for one DE table
plot_volcano <- function(de, title) {
  # Pick the 15 most significant genes to label
  top_labels <- de %>%
    filter(significant) %>%
    slice_min(p_val, n = 15)
  
  # Make the plot
  p <- ggplot(de, aes(x = avg_log2FC, y = -log10(p_val), colour = significant)) +
    geom_point(size = 1) +
    scale_colour_manual(values = c("grey", "red")) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
    geom_text_repel(data = top_labels, aes(label = gene), size = 3, colour = "black", max.overlaps = Inf) +
    theme_bw() +
    labs(title = title,
         x = "log2 fold change (T2D / healthy)",
         y = "-log10 p-value")
  
  # Give the plot back
  return(p)
}

# Differential expression: Beta and Alpha
beta_deseq  <- run_deseq2("Beta")
alpha_deseq <- run_deseq2("Alpha")

# Check: median fold change should be close to 0
median(beta_deseq$avg_log2FC, na.rm = TRUE)
median(alpha_deseq$avg_log2FC, na.rm = TRUE)

# Number of significant genes (Benjamini-Hochberg adjusted p < 0.05)
sum(beta_deseq$p_val_BH < 0.05, na.rm = TRUE)
sum(alpha_deseq$p_val_BH < 0.05, na.rm = TRUE)

# Number of significant genes (BH p < 0.05 and |log2FC| > 1)
sum(beta_deseq$significant)
sum(alpha_deseq$significant)

# Volcano plots
p <- plot_volcano(beta_deseq, "Beta cells: T2D vs healthy")
p
ggsave("volcano_beta.png", p, width = 7, height = 6)

p <- plot_volcano(alpha_deseq, "Alpha cells: T2D vs healthy")
p
ggsave("volcano_alpha.png", p, width = 7, height = 6)

# Top 6 significant genes in beta cells
top_beta <- beta_deseq %>%
  filter(significant) %>%
  slice_min(p_val, n = 6) %>%
  pull(gene)
top_beta

# Keep only beta cells
beta_cells <- subset(seu, celltype == "Beta")
beta_cells

# Violin plots of top DE genes in single beta cells
p <- VlnPlot(beta_cells, features = top_beta, group.by = "disease",
             pt.size = 0, ncol = 3)
p
ggsave("violin_top_beta.png", p, width = 11, height = 7)

# Top 6 significant genes in alpha cells
top_alpha <- alpha_deseq %>%
  filter(significant) %>%
  slice_min(p_val, n = 6) %>%
  pull(gene)
top_alpha

# Keep only alpha cells
alpha_cells <- subset(seu, celltype == "Alpha")
alpha_cells

# Violin plots of top DE genes in single alpha cells
p <- VlnPlot(alpha_cells, features = top_alpha, group.by = "disease",
             pt.size = 0, ncol = 3)
p
ggsave("violin_top_alpha.png", p, width = 11, height = 7)

# Which donors express the top beta genes?
p <- DotPlot(beta_cells, features = top_beta, group.by = "donor") + RotatedAxis()
p
ggsave("dotplot_top_beta_by_donor.png", p, width = 8, height = 6)

# Which donors express the top alpha genes?
p <- DotPlot(alpha_cells, features = top_alpha, group.by = "donor") + RotatedAxis()
p
ggsave("dotplot_top_alpha_by_donor.png", p, width = 8, height = 6)

# Table of significant genes (alpha and beta)
top_table <- bind_rows(
  beta_deseq %>% filter(significant) %>% mutate(celltype = "Beta"),
  alpha_deseq %>% filter(significant) %>% mutate(celltype = "Alpha")
) %>%
  select(celltype, gene, avg_log2FC, p_val, p_val_BH) %>%
  arrange(celltype, p_val) %>%
  rownames(top_table) <- NULL

top_table
write.csv(top_table, "DE_significant_genes_alpha_beta.csv", row.names = FALSE)

# Check: Seurat's FindMarkers wrapper (not used for final results)
# Seurat's fold changes were shifted (median ~0.93), so we switched to DESeq2 directly
pseudo$group <- paste(pseudo$celltype, pseudo$disease, sep = "_")
Idents(pseudo) <- "group"

run_de <- function(celltype_name) {
  # 1. DESeq2 test through Seurat: T2D group vs healthy group of this cell type
  de <- FindMarkers(pseudo,
                    ident.1 = paste0(celltype_name, "_type II diabetes mellitus"),
                    ident.2 = paste0(celltype_name, "_normal"),
                    test.use = "DESeq2")
  
  # 2. Add Benjamini-Hochberg adjusted p-values
  de$p_val_BH <- p.adjust(de$p_val, method = "BH")
  
  # 3. Add gene names as a column and mark significant genes
  de$gene <- rownames(de)
  de$significant <- de$p_val_BH < 0.05 & abs(de$avg_log2FC) > 1
  de$significant[is.na(de$significant)] <- FALSE
  
  # 4. Save the table
  write.csv(de, paste0("DE_", celltype_name, "_T2D_vs_normal.csv"))
  
  # 5. Give the table back
  return(de)
}

beta_de <- run_de("Beta")
median(beta_de$avg_log2FC)