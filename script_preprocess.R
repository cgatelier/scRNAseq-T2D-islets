#----------Preprocessing----------

#install.packages("Matrix")
library(Matrix)
library(Seurat)
library(tidyverse)

setwd("D:/bioinfo_rnaseq")
list.files(recursive = TRUE)


#loading raw counts table
counts <- ReadMtx(
  mtx = "E-GEOD-81608-quantification-raw-files/E-GEOD-81608.aggregated_filtered_counts.mtx",
  features = "E-GEOD-81608-quantification-raw-files/E-GEOD-81608.aggregated_filtered_counts.mtx_rows",
  cells = "E-GEOD-81608-quantification-raw-files/E-GEOD-81608.aggregated_filtered_counts.mtx_cols",
  feature.column = 1,
  cell.column = 1
)

dim(counts)
head(counts)


#loading experimental design
meta <- read.delim("ExpDesign-E-GEOD-81608.tsv", check.names = FALSE)
colnames(meta)
head(meta, 3)


head(colnames(counts))
head(meta[[1]])
#Does it match ? Yes

#Convert the genes name
library(org.Hs.eg.db)
BiocManager::install("EnsDb.Hsapiens.v86")  
library(EnsDb.Hsapiens.v86)

sym <- mapIds(org.Hs.eg.db, keys = rownames(counts),
              keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first")
mt <- genes(EnsDb.Hsapiens.v86, filter = SeqNameFilter("MT"))

#keep mitochondrial genes
idx   <- match(rownames(counts), mt$gene_id)
is_mt <- !is.na(idx)
sym[is_mt] <- mt$gene_name[idx[is_mt]]


sym[is.na(sym)] <- rownames(counts)[is.na(sym)]

counts2 <- counts
rownames(counts2) <- make.unique(unname(sym))

grep("^MT-", rownames(counts2), value = TRUE)


#align experimental design with the counts matrix and create seurat object
rownames(meta) <- meta[[1]] #first column = cell IDs, used as row names
seu <- CreateSeuratObject(counts2, meta.data = meta, min.cells = 3, min.features = 200)
dim(seu)
#parameters as the Seurat tutorial 
head(seu@meta.data)
colnames(seu@meta.data)
#I want to simplify the names of the columns
seu$donor <- seu[["Sample Characteristic[individual]", drop = TRUE]]
seu$disease <- seu[["Sample Characteristic[disease]", drop = TRUE]]
seu$celltype_ref <- seu[["Sample Characteristic[inferred cell type - ontology labels]", drop = TRUE]]
seu$sex <- seu[["Sample Characteristic[sex]", drop = TRUE]]

table(seu_clustered$disease)
table(seu_clustered$celltype_ref)
table(seu_clustered$donor, seu_clustered$disease)


#visualise
library(ggplot2)
FeatureScatter(seu_clustered, "nCount_RNA", "nFeature_RNA", group.by = "disease") +
  scale_x_log10()

seu <- JoinLayers(seu)

VlnPlot_clone <- function(object, features, group.by = NULL, pt.size = 0.1) {
  
  if (is.null(group.by)) {
    group <- Idents(object)
  } else {
    group <- object[[group.by, drop = TRUE]]
  }
  
  plots <- lapply(features, function(feature) {
    
    df <- FetchData(object, vars = feature)
    df$group <- group
    
    ggplot(df, aes(x = group, y = .data[[feature]], fill = group)) +
      geom_violin(scale = "width", trim = TRUE) +
      geom_jitter(size = pt.size, alpha = 0.4, width = 0.2) +
      theme_classic() +
      labs(title = feature, x = NULL, y = NULL)+ 
      theme(axis.text.x = element_text(angle = 45, hjust = 1),legend.position = "none")
  })
  
  patchwork::wrap_plots(plots)
}#AI bc volcanoplot wouldn't work :(

VlnPlot_clone(seu, features = c("nCount_RNA", "nFeature_RNA"), group.by = "disease")
VlnPlot_clone(seu, features = c("nCount_RNA", "nFeature_RNA"), group.by = "donor")

#mitochondrial genes
seu <- Seurat::PercentageFeatureSet(seu, 
                                   pattern = "^MT-", 
                                   col.name = "percent.mito")

ncol(seu)
summary(seu$percent.mito)
summary(seu$nFeature_RNA)
#mito low -> very good no need for filtering i guess ??
#authors actually already filtered but they didn't talk about mitochondrial rna but it looks okay

hist(log10(seu$nCount_RNA + 1), breaks = 50)
VlnPlot_clone(seu, features = c("nFeature_RNA", "percent.mito"), group.by = "donor")

table(seu$celltype_ref)
table(seu$disease)

#Actual preprocessing 
seu <- Seurat::NormalizeData(seu, normalization.method = "LogNormalize", scale.factor = 10000)
Seurat::GetAssayData(seu)[1:10,1:10]

seu <- Seurat::FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000)

top10 <- head(Seurat::VariableFeatures(seu), 10)
top10
vf_plot <- Seurat::VariableFeaturePlot(seu)
Seurat::LabelPoints(plot = vf_plot, points = top10, repel = TRUE)
#Some genes part of the contaminated cells the authors removed

seu <- Seurat::ScaleData(seu, features = rownames(seu))

#PCA
seu <- Seurat::RunPCA(seu, features = Seurat::VariableFeatures(seu))
Seurat::ElbowPlot(seu, ndims = 30)
Seurat::DimPlot(seu, reduction = "pca", group.by = "celltype_ref")
Seurat::DimPlot(seu, reduction = "pca", group.by = "donor")
Seurat::DimPlot(seu, reduction = "pca", pt.size = 0.8) + Seurat::NoLegend()


#weird-> contaminated cells -> we flag them to remove them with help of AI
Seurat::FeaturePlot(seu, features = c("COL1A1", "SPARC", "REG1A", "INS"), reduction = "pca")
expr <- Seurat::FetchData(seu, vars = c("COL1A1", "COL1A2", "SPARC", "REG1A", "PRSS1", "CPA1"))


table(expr$COL1A1 > 1)
table(expr$REG1A > 1)

seu$nonislet <- expr$COL1A1 > 1 | expr$COL1A2 > 1 | expr$SPARC > 1 |
  expr$REG1A > 1  | expr$PRSS1 > 1  | expr$CPA1 > 1
table(seu$nonislet)

#Start again with not these cells and a backup with all of them
seu_all <- seu #backup with all 1,600 cells
seu <- subset(seu, subset = nonislet == FALSE)
ncol(seu) #should be 1513

seu <- Seurat::FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000)
seu <- Seurat::ScaleData(seu, features = rownames(seu))
seu <- Seurat::RunPCA(seu, features = Seurat::VariableFeatures(seu))
Seurat::ElbowPlot(seu, ndims = 30)
Seurat::DimPlot(seu, reduction = "pca", group.by = "celltype_ref")

#still some issues with contaminated cells

print(seu[["pca"]], dims = 1, nfeatures = 15) #which genes drive pc1
pc1 <- Seurat::Embeddings(seu, "pca")[, 1] #how many contaminated cells still
sum(pc1 < -8)

#we cut other contaminated cells
duct <- Seurat::FetchData(seu, vars = c("KRT19", "KRT7", "CFTR", "TACSTD2", "MMP7"))
summary(duct)

pc1 <- Seurat::Embeddings(seu, "pca")[, 1]
tapply(duct$KRT19, pc1 < -8, summary) #compare KRT19 in outliers vs the rest

seu$ductal <- pc1 < -8
table(seu$ductal)

seu <- subset(seu, subset = ductal == FALSE)
ncol(seu)

#in total we removed 125 cells, differs of 17 cells from the authors

seu <- Seurat::FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000)
seu <- Seurat::ScaleData(seu, features = rownames(seu))
seu <- Seurat::RunPCA(seu, features = Seurat::VariableFeatures(seu))
Seurat::ElbowPlot(seu, ndims = 30)
#let's choose 10PCs
Seurat::DimPlot(seu_clustered, reduction = "pca", group.by = "celltype_ref")
Seurat::DimPlot(seu, reduction = "pca", group.by = "donor")
Seurat::DimPlot(seu, reduction = "pca", group.by = "disease")
Seurat::DimPlot(seu_clustered, reduction = "pca", cols=rep("#F8766D",4), pt.size=0.8) + Seurat::NoLegend()
Seurat::DimHeatmap(seu_clustered, dims = 1:10, cells = 500, balanced = TRUE)

#save
saveRDS(seu, "seu_clean_pca.rds")

#UMAP
seu_clustered <- Seurat::RunUMAP(seu_clustered, dims = 1:10, seed.use = 42) #seed is use for reproduction
Seurat::DimPlot(seu_clustered, reduction = "umap", group.by = "celltype_ref")
Seurat::DimPlot(seu_clustered, reduction = "umap", group.by = "donor")
Seurat::DimPlot(seu_clustered, reduction = "umap", group.by = "disease")
saveRDS(seu, "seu_clean_umap.rds")

#Clustering by Louvain

seu <- Seurat::FindNeighbors(seu, dims = 1:10)
seu <- Seurat::FindClusters(seu, resolution = 0.5)
seu<- Seurat::FindClusters(seu, resolution = c(0.2,0.3,0.4, 0.5))
seu <- Seurat::FindClusters(seu, resolution = 0.1)
library(clustree)
clustree::clustree(seu@meta.data[,grep("RNA_snn_res", colnames(seu@meta.data))],
                   prefix = "RNA_snn_res.")

DimPlot(seu, reduction = "umap", group.by = "RNA_snn_res.0.4", label = TRUE)
Seurat::DimPlot(seu, reduction = "umap", group.by = "RNA_snn_res.0.3", label=TRUE)
Seurat::DimPlot(seu, reduction = "umap", group.by = "RNA_snn_res.0.2", label=TRUE)
Seurat::DimPlot(seu_clustered, reduction = "umap", group.by = "RNA_snn_res.0.1", label=TRUE)
#we keep 0.1 because each island is actually a cluster
table(seu$RNA_snn_res.0.1, seu$celltype_ref)

seu$cluster_louvain <- seu$RNA_snn_res.0.1
seu <- Seurat::SetIdent(seu, value = "cluster_louvain")
saveRDS(seu, "seu_clustered.rds")
