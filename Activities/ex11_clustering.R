# Chapter 11 — Clustering (R). Run: Rscript ex11_clustering.R
# Requires: cluster, mclust, dbscan, igraph (CRAN)
suppressPackageStartupMessages({ library(cluster); library(mclust); library(dbscan); library(igraph) })
set.seed(11)

mk <- function(n, c, sd) { x <- matrix(rnorm(n * 10, 0, sd), n); x[, 1] <- x[, 1] + c[1]; x[, 2] <- x[, 2] + c[2]; x }
t <- runif(200, -4, 4); el <- matrix(rnorm(2000, 0, 0.3), 200); el[, 1] <- el[, 1] + t; el[, 2] <- el[, 2] - 6 + 0.3 * t
X <- rbind(mk(400, c(0, 0), 1), mk(150, c(6, 0), 0.6), mk(60, c(3, 5), 0.4), el)
truth <- rep(1:4, c(400, 150, 60, 200))
ari <- adjustedRandIndex
sil <- function(lab, X) mean(silhouette(lab, dist(X))[, "sil_width"])

cat("1. k-means: k, total within SS, silhouette, ARI\n")
for (k in 2:7) {
  km <- kmeans(X, k, nstart = 10)
  cat(sprintf("   k=%d  WSS=%8.0f  silhouette=%.3f  ARI=%.2f\n", k, km$tot.withinss, sil(km$cluster, X), ari(truth, km$cluster)))
}
gap <- clusGap(X, kmeans, K.max = 7, B = 10, nstart = 10, verbose = FALSE)
cat("   gap statistic picks k =", maxSE(gap$Tab[, "gap"], gap$Tab[, "SE.sim"], method = "firstSEmax"), "\n")

cat("\n2. Algorithms (ARI vs truth)\n")
d <- dist(X)
res <- list("k-means k=4" = kmeans(X, 4, nstart = 10)$cluster)
for (m in c("ward.D2", "complete", "average", "single")) res[[paste("hclust", m)]] <- cutree(hclust(d, m), 4)
mc <- Mclust(X, G = 2:7, verbose = FALSE)
res[[sprintf("Mclust (BIC picks k=%d)", mc$G)]] <- mc$classification
res[["HDBSCAN minPts=30"]] <- hdbscan(X, minPts = 30)$cluster
knn <- kNN(X, k = 15)$id
edges <- cbind(rep(seq_len(nrow(X)), 15), as.vector(knn))
g <- simplify(graph_from_edgelist(edges, directed = FALSE))
for (r in c(0.05, 0.2, 1)) res[[paste("Leiden res =", r)]] <- membership(cluster_leiden(g, objective_function = "modularity", resolution = r))
for (n in names(res)) cat(sprintf("   %-26s ARI=%.2f  clusters=%d\n", n, ari(truth, res[[n]]), length(setdiff(unique(res[[n]]), 0))))

cat("\n3. Homogeneous noise blob\n")
blob <- matrix(rnorm(8000), 800)
gb <- simplify(graph_from_edgelist(cbind(rep(1:800, 15), as.vector(kNN(blob, 15)$id)), directed = FALSE))
cat("   Leiden res=1 finds", max(membership(cluster_leiden(gb, objective_function = "modularity"))), "'clusters' in noise\n")

cat("\n4. Stability (ARI full vs 80% subsample, 10 reps)\n")
stab <- function(X, k) mean(replicate(10, { i <- sample(nrow(X), 0.8 * nrow(X)); full <- kmeans(X, k, nstart = 10)$cluster
  ari(full[i], kmeans(X[i, ], k, nstart = 10)$cluster) }))
cat(sprintf("   k=4 real %.2f | k=8 real %.2f | k=4 noise %.2f\n", stab(X, 4), stab(X, 8), stab(blob, 4)))

# YOUR TURN: heatmap(X[order(res[[1]]), 1:5]); try Seurat::FindClusters at several resolutions;
# clustree (CRAN) to visualise how clusters split as resolution grows.
