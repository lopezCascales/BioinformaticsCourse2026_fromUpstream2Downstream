# Chapter 10 — Dimensionality reduction (base R). Run: Rscript ex10_dimred.R
# Optional: Rtsne, uwot (CRAN); PCAtools (Bioconductor)
set.seed(10)
N <- 300; G <- 2000
group <- rep(0:2, each = 100); gradient <- runif(N); libsize <- rlnorm(N, 0, 0.5)
base <- rlnorm(G, 2, 1.2)
lfc <- matrix(0, 3, G); lfc[1, 1:60] <- 1.5; lfc[2, 61:120] <- 1.5; lfc[3, 121:180] <- 1.5
mu <- outer(libsize, base) * exp(lfc[group + 1, ])
mu[, 181:230] <- mu[, 181:230] * exp(2 * gradient)
counts <- matrix(rnbinom(N * G, size = 5, mu = mu), N)
logx <- log2(counts / rowSums(counts) * 1e4 + 1)

# 1. SVD by hand vs prcomp ------------------------------------------------------
Xc <- scale(logx, scale = FALSE); s <- svd(Xc)
var_svd <- s$d^2 / sum(s$d^2)
pc <- prcomp(logx)
stopifnot(isTRUE(all.equal(var_svd, pc$sdev^2 / sum(pc$sdev^2))))
stopifnot(isTRUE(all.equal(abs(s$u[, 1] * s$d[1]), abs(unname(pc$x[, 1])))))
cat("1. Variance explained PC1-5 (%):", round(100 * var_svd[1:5], 1), "\n")

# 2. Preprocessing ----------------------------------------------------------------
cat("\n2. What drives PC1?\n")
for (lab in c("raw counts", "log-normalised", "log + scaled")) {
  X <- switch(lab, "raw counts" = counts, "log-normalised" = logx, "log + scaled" = scale(logx))
  X[is.na(X)] <- 0
  p <- prcomp(X, rank. = 2)
  top <- order(-abs(p$rotation[, 1]))[1:20]
  cat(sprintf("  %-15s PC1 var %5.1f%%  signal genes in top-20 loadings %3.0f%%  |cor(PC1, log libsize)| %.2f\n",
              lab, 100 * p$sdev[1]^2 / sum(p$sdev^2), 100 * mean(top <= 230), abs(cor(p$x[, 1], log(libsize)))))
}

# 3. Parallel analysis --------------------------------------------------------------
perm <- replicate(5, { Xp <- apply(logx, 2, sample); d <- svd(scale(Xp, scale = FALSE), nu = 0, nv = 0)$d; (d^2 / sum(d^2))[1:20] })
thr <- apply(perm, 1, quantile, 0.95)
cat("\n3. Parallel analysis keeps", which(var_svd[1:20] <= thr)[1] - 1, "PCs\n")

# 4. Loadings --------------------------------------------------------------------------
for (k in 1:3) cat(sprintf("4. PC%d top genes: %s\n", k, paste(sort(order(-abs(pc$rotation[, k]))[1:10]), collapse = " ")))

# 5. MDS and (optional) t-SNE / UMAP -------------------------------------------------
pcs <- pc$x[, 1:5]
D <- dist(pcs)
mds <- cmdscale(D, k = 2)
cat(sprintf("\n5. Classical MDS on PCs: Spearman(dist) = %.2f (MDS on Euclidean == PCA)\n",
            cor(D, dist(mds), method = "spearman")))
if (requireNamespace("Rtsne", quietly = TRUE)) {
  ts <- Rtsne::Rtsne(pcs, perplexity = 30, pca = FALSE)$Y
  cat(sprintf("   t-SNE Spearman(dist) = %.2f\n", cor(D, dist(ts), method = "spearman")))
} else cat("   (Rtsne not installed: install.packages('Rtsne'))\n")
if (requireNamespace("uwot", quietly = TRUE)) {
  um <- uwot::umap(pcs, n_neighbors = 15)
  cat(sprintf("   UMAP  Spearman(dist) = %.2f\n", cor(D, dist(um), method = "spearman")))
} else cat("   (uwot not installed: install.packages('uwot'))\n")

# YOUR TURN: plot(pc$x[,1:2], col = group + 1); plot(gradient, pc$x[,3]); choose top-500 HVGs first.
