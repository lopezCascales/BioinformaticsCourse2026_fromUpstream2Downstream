# Chapter 00 — Matrices and functional programming (R)
# Run: Rscript ex00_matrices_and_map.R
# Requires: purrr (install.packages("purrr"))

set.seed(42)
library(purrr)

# ---------------------------------------------------------------
# 1. A gene x sample matrix (as in RNA-seq)
# ---------------------------------------------------------------
n_genes <- 500
n_samples <- 8
group <- rep(c("ctrl", "treat"), each = 4)

counts <- matrix(rnbinom(n_genes * n_samples, mu = 100, size = 5),
                 nrow = n_genes,
                 dimnames = list(paste0("gene", 1:n_genes),
                                 paste0("S", 1:n_samples)))
# 50 genes "respond" to treatment (x4)
counts[1:50, group == "treat"] <- counts[1:50, group == "treat"] * 4

cat("Dimensions:", dim(counts), "\n")

# ---------------------------------------------------------------
# 2. for loop vs purrr::map()
# ---------------------------------------------------------------
summarise_sample <- function(x) {
  c(lib_size = sum(x), detected = sum(x > 0), median = median(x))
}

# a) loop style
res_loop <- list()
for (i in seq_len(ncol(counts))) {
  res_loop[[i]] <- summarise_sample(counts[, i])
}

# b) functional style
samples <- colnames(counts)
res_map <- map(samples, ~ summarise_sample(counts[, .x]))

stopifnot(identical(unname(res_loop), res_map))
cat("Loop and map() give the same result ✔\n")

# map_dfr returns a data frame directly
qc_table <- map_dfr(set_names(samples), ~ as.list(summarise_sample(counts[, .x])),
                    .id = "sample")
print(qc_table)

# ---------------------------------------------------------------
# 3. PCA = linear algebra on the matrix
# ---------------------------------------------------------------
logc <- log2(counts + 1)
pca <- prcomp(t(logc), scale. = FALSE)   # samples in rows
var_expl <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
cat("Variance explained PC1/PC2:", var_expl[1:2], "%\n")
print(data.frame(sample = samples, group, PC1 = round(pca$x[, 1], 2)))

# ---------------------------------------------------------------
# YOUR TURN
# 1. Rewrite with map_dbl() a loop that computes the coefficient of
#    variation (sd/mean) of each gene.
# 2. Remove the 50 responder genes and redo the PCA: what happens to PC1?
# 3. Plot the PCA: plot(pca$x[,1:2], col = factor(group), pch = 19)
# ---------------------------------------------------------------
