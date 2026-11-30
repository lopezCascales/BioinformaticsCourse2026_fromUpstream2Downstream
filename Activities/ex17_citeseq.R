# Chapter 17 — CITE-seq ADT normalisation (CLR, dsb) and HTO demux in base R (+ mclust)
# Run: Rscript ex17_citeseq.R     Optional: dsb (CRAN), Seurat (CRAN) for the real functions
suppressPackageStartupMessages(library(mclust))
set.seed(17)
types <- c("CD4T", "CD8T", "B", "Mono")
proteins <- c("CD3", "CD4", "CD8", "CD19", "CD14", "CD16", "CD45RA", "HLA-DR", "IsoG1", "IsoG2b")
positive <- list(CD4T = c("CD3", "CD4", "CD45RA"), CD8T = c("CD3", "CD8", "CD45RA"),
                 B = c("CD19", "HLA-DR", "CD45RA"), Mono = c("CD14", "CD16", "HLA-DR", "CD4"))
ambient <- setNames(runif(10, 3, 15), proteins)
n <- 1500; ne <- 4000
ctype <- sample(types, n, TRUE, c(0.35, 0.2, 0.2, 0.25)); tech <- rlnorm(n, 0, 0.4)
ADT <- t(vapply(seq_len(n), function(i) {
  mu <- ambient * 2 * tech[i]
  for (p in positive[[ctype[i]]]) mu[p] <- mu[p] + rlnorm(1, log(if (p == "CD4" && ctype[i] == "Mono") 60 else 300), 0.4) * tech[i]
  rpois(10, mu) }, numeric(10))); colnames(ADT) <- proteins
EMPTY <- matrix(rpois(ne * 10, outer(rlnorm(ne, 0, 0.3), ambient)), ne)

clr <- function(x, margin) {                       # Seurat CLR; margin 1 = per feature, 2 = per cell
  if (margin == 2) t(apply(x, 1, function(v) log1p(v / exp(mean(log1p(v))))))
  else apply(x, 2, function(v) log1p(v / exp(mean(log1p(v)))))
}
dsb_norm <- function(cells, empty, iso) {
  lc <- log(cells + 10); le <- log(empty + 10)
  z <- sweep(sweep(lc, 2, colMeans(le)), 2, apply(le, 2, sd), "/")
  mu1 <- apply(z, 1, function(v) min(Mclust(v, G = 2, verbose = FALSE, modelNames = "E")$parameters$mean))
  techv <- rowMeans(cbind(mu1, z[, iso]))
  z - outer(techv - mean(techv), apply(z, 2, function(y) coef(lm(y ~ techv))[2]))
}
D <- dsb_norm(ADT, EMPTY, c("IsoG1", "IsoG2b"))
dprime <- function(v, p) { pos <- vapply(ctype, function(t) p %in% positive[[t]], TRUE)
  (mean(v[pos]) - mean(v[!pos])) / sqrt((var(v[pos]) + var(v[!pos])) / 2) }
norms <- list(log1p = log1p(ADT), CLR1 = clr(ADT, 1), CLR2 = clr(ADT, 2), dsb = D)
cat("1. d' positive vs negative cells:\n")
print(round(sapply(norms, function(m) sapply(proteins[1:8], function(p) dprime(m[, p], p))), 2))

# 2. HTO demux
smp <- sample(0:2, n, TRUE); HTO <- matrix(rpois(n * 3, 20), n); status <- rep("singlet", n)
for (i in 1:n) { r <- runif(1)
  if (r < 0.04) { status[i] <- "negative"; next }
  HTO[i, smp[i] + 1] <- HTO[i, smp[i] + 1] + rlnorm(1, log(400), 0.5)
  if (r < 0.10) { o <- (smp[i] + sample(1:2, 1)) %% 3 + 1; HTO[i, o] <- HTO[i, o] + rlnorm(1, log(400), 0.5); status[i] <- "doublet" } }
h <- clr(HTO, 1)
pos <- sapply(1:3, function(j) { km <- kmeans(h[, j], 2, nstart = 10); low <- km$cluster == which.min(km$centers)
  h[, j] > quantile(h[low, j], 0.99) })
call <- ifelse(rowSums(pos) == 0, "negative", ifelse(rowSums(pos) > 1, "doublet", "singlet"))
cat(sprintf("\n2. HTO demux accuracy %.3f\n", mean(call == status))); print(table(truth = status, called = call))
stopifnot(mean(call == status) > 0.95)
if (requireNamespace("dsb", quietly = TRUE)) cat("dsb installed: try dsb::DSBNormalizeProtein(cell_protein_matrix = t(ADT), empty_drop_matrix = t(EMPTY), denoise.counts = TRUE, use.isotype.control = TRUE, isotype.control.name.vec = c('IsoG1','IsoG2b'))\n")
