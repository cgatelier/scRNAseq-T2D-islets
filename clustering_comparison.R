
# Part 3A: Clustering comparison
# Dataset: E-GEOD-81608
# Input: seu_clustered.rds

library(Seurat)
library(cluster)
library(mclust)
library(aricode)

# 1. Load preprocessed data

seu <- readRDS("seu_clustered.rds")
meta <- seu[[]]

stopifnot(
  identical(rownames(meta), colnames(seu)),
  all(c("cluster_louvain", "celltype_ref") %in% names(meta))
)

louvain <- as.character(meta$cluster_louvain)
reference <- as.character(meta$celltype_ref)

stopifnot(!anyNA(louvain), !anyNA(reference))

# Use the same PCA representation as Louvain

X <- Embeddings(seu, "pca")[colnames(seu), 1:10]
umap <- Embeddings(seu, "umap")[colnames(seu), 1:2]

stopifnot(all(is.finite(X)), all(is.finite(umap)))

# 2. K-means and cluster number selection

D <- dist(X)

mean_silhouette <- function(labels) {
  mean(
    silhouette(as.integer(factor(labels)), D)[, "sil_width"]
  )
}

fit_kmeans <- function(k) {
  set.seed(42)
  kmeans(X, centers = k, nstart = 25,
         iter.max = 200, algorithm = "Hartigan-Wong")
}

ks <- 2:10
fits <- lapply(ks, fit_kmeans)
names(fits) <- as.character(ks)

scores <- data.frame(
  k = ks,
  wss = sapply(fits, function(x) x$tot.withinss),
  silhouette = sapply(fits, function(x) {
    mean_silhouette(x$cluster)
  }),
  ifault = sapply(fits, function(x) {
    if (is.null(x$ifault)) 0L else x$ifault
  })
)

valid <- which(scores$ifault == 0 &
                 is.finite(scores$silhouette))

stopifnot(length(valid) > 0)

best_k <- scores$k[valid[which.max(scores$silhouette[valid])]]
matched_k <- length(unique(louvain))

stopifnot(matched_k %in% ks)

matched <- fits[[as.character(matched_k)]]
selected <- fits[[as.character(best_k)]]

stopifnot(is.null(matched$ifault) || matched$ifault == 0)

print(scores)

# 3. Compare clustering algorithms

partitions <- list(
  Louvain = louvain,
  Kmeans_matched = matched$cluster,
  Kmeans_selected = selected$cluster
)

# Encode labels as consecutive integers for NMI

nmi <- function(a, b) {
  aricode::NMI(
    match(a, unique(a)) - 1L,
    match(b, unique(b)) - 1L
  )
}

metrics <- do.call(rbind, lapply(names(partitions), function(method) {
  labels <- partitions[[method]]
  
  data.frame(
    method = method,
    clusters = length(unique(labels)),
    silhouette = mean_silhouette(labels),
    ARI_vs_Louvain = adjustedRandIndex(louvain, labels),
    NMI_vs_Louvain = nmi(louvain, labels),
    ARI_vs_reference = adjustedRandIndex(reference, labels),
    NMI_vs_reference = nmi(reference, labels)
  )
}))

print(metrics)

# Compare cluster composition with reference annotations

print(table(Louvain = louvain, Reference = reference))
print(table(Kmeans = selected$cluster, Reference = reference))

# Match numerical cluster labels for visual comparison

overlap <- table(Louvain = louvain, Kmeans = matched$cluster)

best_columns <- apply(overlap, 1, which.max)
stopifnot(!anyDuplicated(best_columns))

mapping <- setNames(rownames(overlap),
                    colnames(overlap)[best_columns])

aligned <- unname(mapping[as.character(matched$cluster)])

stopifnot(!anyNA(aligned))

agreement <- mean(louvain == aligned)

print(overlap)
cat("Matched cell agreement:", round(100 * agreement, 2), "%\n")
cat("Best silhouette K:", best_k, "\n")

# 4. Save essential results

out <- "clustering_results"
dir.create(out, showWarnings = FALSE)

assignments <- data.frame(
  cell_id = colnames(seu),
  louvain = louvain,
  kmeans_matched = matched$cluster,
  kmeans_aligned = aligned,
  kmeans_selected = selected$cluster,
  reference = reference
)

write.csv(scores, file.path(out, "k_selection.csv"),
          row.names = FALSE)

write.csv(metrics, file.path(out, "clustering_metrics.csv"),
          row.names = FALSE)

write.csv(assignments, file.path(out, "cell_assignments.csv"),
          row.names = FALSE)

# 5. Clustering visualisation

colours <- setNames(
  hcl.colors(length(unique(louvain)), "Dark 3"),
  sort(unique(louvain))
)

draw_umap <- function(labels, title) {
  plot(umap, col = colours[labels],
       pch = 16, cex = 0.5, asp = 1,
       xlab = "UMAP 1", ylab = "UMAP 2",
       main = title)
}

draw_figure <- function() {
  png(file.path(out, "clustering_comparison.png"),
      width = 3000, height = 2200, res = 300)
  
  on.exit(dev.off())
  par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
  
  draw_umap(louvain, "A. Louvain")
  draw_umap(aligned, paste0("B. K-means (K = ", matched_k, ")"))
  
  plot(scores$k, scores$wss,
       type = "b", pch = 19,
       xlab = "Number of clusters",
       ylab = "Within-cluster sum of squares",
       main = "C. Elbow method")
  
  plot(scores$k, scores$silhouette,
       type = "b", pch = 19,
       xlab = "Number of clusters",
       ylab = "Mean silhouette",
       main = "D. Silhouette analysis")
  
  abline(v = best_k, col = "red", lty = 2)
  abline(v = matched_k, col = "blue", lty = 2)
  
  legend("bottomleft",
         legend = c("Best silhouette", "Matched K"),
         col = c("red", "blue"),
         lty = 2, bty = "n", cex = 0.8)
}

draw_figure()

sessionInfo()

