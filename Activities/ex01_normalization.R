# Chapter 01 — Normalization implemented by hand (base R)
# Run: Rscript ex01_normalization.R
# Goal: understand what CPM, RPKM, TPM and DESeq2 do under the hood.

set.seed(1)

# ---------------------------------------------------------------
# 1. Simulated data with the THREE problems from slide 2
#    - different depth, different gene length, composition
# ---------------------------------------------------------------
n_genes <- 1000
gene_len_kb <- runif(n_genes, 0.5, 10)                  # length in kb
true_expr <- rlnorm(n_genes, meanlog = 3, sdlog = 1)    # "true" level

simulate_sample <- function(depth, expr) {
  p <- expr * gene_len_kb            # long genes capture more reads
  as.vector(rmultinom(1, depth, p / sum(p)))
}

depths <- c(A1 = 5e6, A2 = 10e6, B1 = 5e6, B2 = 20e6)
expr_B <- true_expr
expr_B[1:5] <- expr_B[1:5] * 200      # composition: 5 huge genes in B

counts <- cbind(
  A1 = simulate_sample(depths["A1"], true_expr),
  A2 = simulate_sample(depths["A2"], true_expr),
  B1 = simulate_sample(depths["B1"], expr_B),
  B2 = simulate_sample(depths["B2"], expr_B)
)
rownames(counts) <- paste0("g", 1:n_genes)
# Genes 6..1000 do NOT change between A and B.

# ---------------------------------------------------------------
# 2. Methods
# ---------------------------------------------------------------
cpm <- function(x) t(t(x) / colSums(x)) * 1e6

rpkm <- function(x, len_kb) {
  per_million <- colSums(x) / 1e6
  t(t(x) / per_million) / len_kb          # 1st depth, 2nd length
}

tpm <- function(x, len_kb) {
  rate <- x / len_kb                        # 1st length
  t(t(rate) / colSums(rate)) * 1e6          # 2nd depth
}

deseq_size_factors <- function(x) {
  keep <- rowSums(x == 0) == 0
  log_geo_mean <- rowMeans(log(x[keep, ]))
  apply(x[keep, ], 2, function(col) exp(median(log(col) - log_geo_mean)))
}

CPM  <- cpm(counts)
RPKM <- rpkm(counts, gene_len_kb)
TPM  <- tpm(counts, gene_len_kb)
sf   <- deseq_size_factors(counts)
DESEQ <- t(t(counts) / sf)

# ---------------------------------------------------------------
# 3. Checks
# ---------------------------------------------------------------
cat("Per-sample sum of TPM  :", round(colSums(TPM)), "\n")
cat("Per-sample sum of RPKM :", round(colSums(RPKM)), "  <- not constant\n\n")

cat("Naive size factors (lib size / mean):\n")
print(round(colSums(counts) / mean(colSums(counts)), 2))
cat("DESeq2 size factors (median of ratios):\n")
print(round(sf / mean(sf), 2))

# B/A fold change of the genes that do NOT change (should be ~1, log2 ~0)
unchanged <- 6:n_genes
lfc <- function(m) median(log2((rowMeans(m[unchanged, 3:4]) + 1) /
                                (rowMeans(m[unchanged, 1:2]) + 1)))
cat("\nMedian log2FC in unchanged genes (ideal = 0):\n")
cat("  CPM   :", round(lfc(CPM), 3),  "  <- composition bias\n")
cat("  DESeq2:", round(lfc(DESEQ), 3), "\n")

# Package equivalents (if installed):
# edgeR::cpm(counts)
# dge <- edgeR::calcNormFactors(edgeR::DGEList(counts), method = "TMM")
# dds <- DESeq2::DESeqDataSetFromMatrix(counts, data.frame(g = c("A","A","B","B")), ~ g)
# DESeq2::sizeFactors(DESeq2::estimateSizeFactors(dds))

# ---------------------------------------------------------------
# 4. Feature scaling: z-score vs min-max vs robust
# ---------------------------------------------------------------
x <- c(rnorm(50, 10, 2), 60)          # one outlier
zscore <- (x - mean(x)) / sd(x)
minmax <- (x - min(x)) / (max(x) - min(x))
robust <- (x - median(x)) / IQR(x)
cat("\nRange of the 50 normal values after scaling:\n")
cat("  z-score:", round(range(zscore[1:50]), 2), "\n")
cat("  min-max:", round(range(minmax[1:50]), 2), " <- squashed by the outlier\n")
cat("  robust :", round(range(robust[1:50]), 2), "\n")

# ---------------------------------------------------------------
# YOUR TURN
# 1. Implement a simplified TMM: M = log2 ratio vs sample A1, trim 30% of M
#    and 5% of A, and compute the mean of the remaining M per sample.
# 2. Remove the composition effect (expr_B <- true_expr) and compare
#    CPM and DESeq2 again: do they still differ?
# 3. Plot hist(log2(CPM[,1]+1)) and hist(CPM[,1]): what does the log do?
# ---------------------------------------------------------------
