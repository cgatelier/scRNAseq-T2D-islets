
# Part 3B: Gene co-expression network
# Dataset: E-GEOD-81608
# Input: seu_clustered.rds



library(Seurat)
library(Matrix)
library(igraph)
library(clusterProfiler)
library(org.Hs.eg.db)
library(AnnotationDbi)

# 1. Load data and select beta cells

seu <- readRDS("seu_clustered.rds")
meta <- seu[[]]

stopifnot(
  identical(rownames(meta), colnames(seu)),
  all(c("celltype_ref", "donor", "disease") %in% names(meta))
)

# Network parameters

min_cells <- 10
min_detection <- 0.20
max_genes <- 300
threshold <- 0.60
thresholds <- c(0.50, 0.60, 0.70, 0.80)

normalize_label <- function(x) {
  trimws(tolower(gsub("[ _-]+", " ", as.character(x))))
}

beta_labels <- c(
  "beta", "beta cell", "beta cells",
  "pancreatic beta cell", "pancreatic B cell",
  "type B pancreatic cell"
)

cells <- rownames(meta)[
  normalize_label(meta$celltype_ref) %in%
    normalize_label(beta_labels)
]

donors <- setNames(as.character(meta[cells, "donor"]), cells)

stopifnot(length(cells) > 0, !anyNA(donors))

donor_counts <- table(donors)
keep_donors <- names(donor_counts)[donor_counts >= min_cells]
cells <- cells[donors[cells] %in% keep_donors]

stopifnot(length(keep_donors) >= 8, length(cells) >= 40)

print(donor_counts)

donor_info <- unique(meta[cells, c("donor", "disease")])
stopifnot(!anyNA(donor_info), !anyDuplicated(donor_info$donor))
print(table(donor_info$disease))

# 2. Select genes and aggregate expression by donor

# Use normalized expression, not raw-count pseudobulk.
# The shared Seurat object is not modified.

E <- SeuratObject::LayerData(seu[["RNA"]], layer = "data")
stopifnot(all(cells %in% colnames(E)), !anyDuplicated(rownames(E)))

E <- E[, cells, drop = FALSE]

stopifnot(all(is.finite(E)), min(E) >= 0)

detection <- Matrix::rowMeans(E > 0)
E <- E[detection >= min_detection, , drop = FALSE]

stopifnot(nrow(E) >= 5)

groups <- split(cells, donors[cells])

obs <- vapply(groups, function(ids) {
  as.numeric(Matrix::rowMeans(E[, ids, drop = FALSE]))
}, numeric(nrow(E)))

rownames(obs) <- rownames(E)

# Rank genes by variance across donor expression profiles

variances <- apply(obs, 1, var)
eligible <- names(variances)[is.finite(variances) & variances > 0]

ranked <- eligible[order(variances[eligible], decreasing = TRUE)]
selected_genes <- head(ranked, max_genes)

stopifnot(length(selected_genes) >= 5)

obs <- obs[selected_genes, , drop = FALSE]

cat("Retained beta cells:", length(cells), "\n")
cat("Independent donors:", ncol(obs), "\n")
cat("Selected genes:", nrow(obs), "\n")

# 3. Construct a positive weighted Spearman network

R <- cor(t(obs), method = "spearman")

stopifnot(all(is.finite(R)), isTRUE(all.equal(R, t(R))))

build_graph <- function(cutoff) {
  A <- R
  diag(A) <- 0
  A[A < cutoff] <- 0
  
  graph_from_adjacency_matrix(
    A, mode = "undirected", weighted = TRUE, diag = FALSE
  )
}

graph_summary <- function(g, cutoff) {
  cc <- components(g)
  
  data.frame(
    threshold = cutoff,
    nodes = vcount(g),
    edges = ecount(g),
    density = edge_density(g),
    components = cc$no,
    isolates = sum(degree(g) == 0),
    largest_component = max(cc$csize)
  )
}

# Compare alternative correlation thresholds

sensitivity <- do.call(rbind, lapply(thresholds, function(t) {
  graph_summary(build_graph(t), t)
}))

g <- build_graph(threshold)

stopifnot(is_simple(g), !is_directed(g), ecount(g) > 0)

print(sensitivity)

# 4. Centrality and community detection

ids <- V(g)$name
cc <- components(g)
weights <- E(g)$weight

deg <- degree(g)
str <- strength(g, weights = weights)

# Inverse correlations represent shortest-path distances

btw <- betweenness(
  g, directed = FALSE,
  weights = 1 / weights, normalized = TRUE
)

set.seed(42)
comm <- cluster_louvain(g, weights = weights)
members <- membership(comm)

# Eigenvector centrality within connected components

ev <- setNames(rep(NA_real_, length(ids)), ids)

for (i in seq_len(cc$no)) {
  subg <- induced_subgraph(g, which(cc$membership == i))
  
  if (ecount(subg) > 0) {
    ev[V(subg)$name] <- eigen_centrality(
      subg, directed = FALSE, weights = E(subg)$weight
    )$vector
  }
}

nodes <- data.frame(
  gene = ids,
  degree = as.numeric(deg[ids]),
  strength = as.numeric(str[ids]),
  betweenness = as.numeric(btw[ids]),
  eigenvector_within_component = as.numeric(ev[ids]),
  component = as.integer(cc$membership[ids]),
  module = as.integer(members[ids])
)

nodes <- nodes[order(-nodes$strength, -nodes$degree, nodes$gene), ]

edges <- as_data_frame(g, what = "edges")

print(head(nodes, 10))
print(table(nodes$module))
cat("Modularity:", modularity(comm), "\n")

# 5. GO Biological Process enrichment

# Convert gene identifiers to Entrez IDs.

db <- org.Hs.eg.db
genes <- nodes$gene

types <- ifelse(
  grepl("^ENSG[0-9]+(\\.[0-9]+)?$", genes), "ENSEMBL",
  ifelse(grepl("^[0-9]+$", genes), "ENTREZID", "SYMBOL")
)

keys <- ifelse(types == "ENSEMBL",
               sub("\\.[0-9]+$", "", genes), genes)

mapping <- setNames(rep(NA_character_, length(genes)), genes)

for (id_type in unique(types)) {
  idx <- which(types == id_type)
  valid <- intersect(unique(keys[idx]),
                     AnnotationDbi::keys(db, keytype = id_type))
  
  if (!length(valid)) next
  
  lookup <- if (id_type == "ENTREZID") {
    data.frame(ENTREZID = valid)
  } else {
    AnnotationDbi::select(db, keys = valid,
                          keytype = id_type, columns = "ENTREZID")
  }
  
  lookup <- unique(lookup[!is.na(lookup$ENTREZID), ])
  ambiguous <- names(which(table(lookup[[id_type]]) > 1))
  lookup <- lookup[!lookup[[id_type]] %in% ambiguous, ]
  
  mapping[idx] <- as.character(
    lookup$ENTREZID[match(keys[idx], lookup[[id_type]])]
  )
}

# Use mapped network genes as the enrichment background.

background <- unique(na.omit(mapping))
stopifnot(length(background) > 0)

cat("Mapped genes:", sum(!is.na(mapping)), "/", length(genes), "\n")

results <- list()

for (m in sort(unique(nodes$module))) {
  members_m <- nodes$gene[nodes$module == m]
  query <- unique(na.omit(mapping[members_m]))
  
  if (length(query) < 5 || length(query) >= length(background)) next
  
  go <- enrichGO(
    gene = query, universe = background,
    OrgDb = db, keyType = "ENTREZID",
    ont = "BP", pAdjustMethod = "BH",
    pvalueCutoff = 1, qvalueCutoff = 1,
    minGSSize = 5, maxGSSize = 500,
    readable = FALSE
  )
  
  df <- as.data.frame(go)
  
  if (nrow(df) > 0) {
    df$module <- m
    results[[as.character(m)]] <- df
  }
}

stopifnot(length(results) > 0)

GO <- do.call(rbind, results)
GO$global_BH <- p.adjust(GO$pvalue, method = "BH")
GO <- GO[order(GO$global_BH, GO$pvalue), ]

significant <- subset(GO, global_BH < 0.05)

cat("GO tests returned:", nrow(GO), "\n")
cat("Significant GO terms:", nrow(significant), "\n")

# 6. Save essential results

out <- "network_results"
dir.create(out, showWarnings = FALSE)

sensitivity$beta_cells <- length(cells)
sensitivity$donors <- ncol(obs)
sensitivity$multigene_modules <- NA_integer_
sensitivity$modularity <- NA_real_

primary <- sensitivity$threshold == threshold

sensitivity$multigene_modules[primary] <-
  sum(table(nodes$module) > 1)

sensitivity$modularity[primary] <- modularity(comm)

write.csv(sensitivity, file.path(out, "network_summary.csv"),
          row.names = FALSE)

write.csv(nodes, file.path(out, "network_nodes.csv"),
          row.names = FALSE)

write.csv(edges, file.path(out, "network_edges.csv"),
          row.names = FALSE)

write.csv(GO, file.path(out, "GO_BP_results.csv"),
          row.names = FALSE)

# 7. Network visualisation

# Exclude isolated nodes only from the drawing.

connected <- induced_subgraph(g, which(degree(g) > 0))
ndf <- nodes[match(V(connected)$name, nodes$gene), ]

module_ids <- sort(unique(ndf$module))
colours <- setNames(
  hcl.colors(length(module_ids), "Dynamic"),
  module_ids
)

set.seed(42)
xy <- layout_with_fr(connected, weights = E(connected)$weight)

labels <- ifelse(ndf$gene %in% head(nodes$gene, 4),
                 ndf$gene, NA_character_)

draw_figure <- function() {
  png(file.path(out, "gene_coexpression.png"),
      width = 3000, height = 2600, res = 300)
  
  on.exit(dev.off())
  layout(matrix(c(1, 1, 2, 3), 2, 2, byrow = TRUE))
  
  par(mar = c(1, 1, 3, 1))
  
  plot(connected, layout = xy,
       vertex.color = colours[as.character(ndf$module)],
       vertex.size = 3 + 8 * sqrt(ndf$strength / max(ndf$strength)),
       vertex.label = labels,
       vertex.label.cex = 0.8,
       vertex.frame.color = NA,
       edge.width = E(connected)$weight,
       edge.color = adjustcolor("grey50", alpha.f = 0.25),
       main = "A. Beta-cell co-expression network")
  
  par(mar = c(4, 6, 3, 1))
  
  hubs <- head(nodes, 8)
  hubs <- hubs[rev(seq_len(nrow(hubs))), ]
  
  barplot(hubs$strength, names.arg = hubs$gene,
          horiz = TRUE, las = 1, col = "steelblue",
          xlab = "Strength", main = "B. Candidate hub genes")
  
  par(mar = c(4, 4, 3, 1))
  
  plot(sensitivity$threshold, sensitivity$edges,
       type = "b", pch = 19,
       xlab = "Spearman threshold",
       ylab = "Number of edges",
       main = "C. Threshold sensitivity")
  
  abline(v = threshold, lty = 2, col = "red")
}

draw_figure()

sessionInfo()
