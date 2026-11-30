# Chapter 16 — Single-cell in R: MAD-based QC and the pseudoreplication trap (base R)
# Run: Rscript ex16_pseudobulk.R
# The full Seurat workflow is shown at the end (runs only if Seurat is installed).
set.seed(16)
G <- 1000; donors <- paste0("D", 1:10); cond <- setNames(rep(c("ctrl", "stim"), each = 5), donors)
de <- 1:30; base <- rlnorm(G, -1, 1.2)
cells <- do.call(rbind, lapply(donors, function(d) {
  eff <- rlnorm(G, 0, 0.35); mu <- base * eff
  if (cond[d] == "stim") mu[de] <- mu[de] * 4
  n <- 170; lib <- rlnorm(n, 8, 0.35)
  m <- t(vapply(lib, function(L) rpois(G, mu / sum(mu) * L), numeric(G)))
  data.frame(donor = d, condition = unname(cond[d]), m, row.names = NULL)
}))
X <- as.matrix(cells[, -(1:2)])

# 1. MAD outliers on log library size (per donor)
mad_low <- function(x, k = 3) x < median(x) - k * mad(x)
ls <- log1p(rowSums(X))
flag <- ave(ls, cells$donor, FUN = function(v) mad_low(v))
cat("1. cells flagged by 3-MAD low library size:", sum(flag == 1), "\n")

# 2. Cell-level test (Wilcoxon on log-normalised) vs pseudobulk (sum per donor, t-test on log-CPM)
lognorm <- log1p(X / rowSums(X) * 1e4)
p_cell <- apply(lognorm, 2, function(g) wilcox.test(g[cells$condition == "stim"], g[cells$condition == "ctrl"])$p.value)
pb <- rowsum(X, cells$donor)                                   # donors x genes (summed counts)
grp <- factor(cond[rownames(pb)]); off <- log(rowSums(pb))
keep <- colSums(pb >= 10) >= 3
p_pb <- rep(NA, G)
p_pb[keep] <- apply(pb[, keep], 2, function(y) {          # quasi-Poisson GLM: models overdispersion (edgeR-like idea)
  f <- glm(y ~ grp + offset(off), family = quasipoisson()); summary(f)$coefficients["grpstim", 4] })
for (nm in c("cell-level Wilcoxon", "pseudobulk quasi-Poisson GLM")) {
  p <- if (startsWith(nm, "cell")) p_cell else p_pb
  s <- which(p.adjust(p, "BH") < 0.05)
  cat(sprintf("2. %-28s significant %4d  true %3d  FALSE %4d\n", nm, length(s), sum(s %in% de), sum(!s %in% de)))
}
cat("   -> use pseudobulk with DESeq2/edgeR/limma (donors = replicates); quasi-Poisson is the simplest count version.\n")

if (requireNamespace("Seurat", quietly = TRUE)) {
  # Standard Seurat v5 workflow (illustrative; not run in my test environment)
  # obj <- Seurat::CreateSeuratObject(t(X), meta.data = cells[, 1:2])
  # obj <- Seurat::NormalizeData(obj); obj <- Seurat::FindVariableFeatures(obj); obj <- Seurat::ScaleData(obj)
  # obj <- Seurat::RunPCA(obj); obj <- Seurat::FindNeighbors(obj, dims = 1:15); obj <- Seurat::FindClusters(obj, resolution = 0.5)
  # obj <- Seurat::RunUMAP(obj, dims = 1:15); Seurat::FindAllMarkers(obj)
  # pb <- Seurat::AggregateExpression(obj, group.by = c("donor", "condition"), return.seurat = TRUE)
  cat("(Seurat available: see the commented workflow at the end of this script)\n")
}
