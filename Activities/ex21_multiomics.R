# Chapter 21 — Multi-omics integration in base R: naive vs block-scaled (MFA), CCA overfitting, fused networks
# Run: Rscript ex21_multiomics.R      Optional: MOFA2, mixOmics (Bioconductor), SNFtool (CRAN)
suppressPackageStartupMessages(library(mclust))
set.seed(21)
n <- 150; subtype <- sample(0:1, n, TRUE)
F <- cbind(ifelse(subtype == 1, 1, -1) + rnorm(n, 0, 0.4), rnorm(n), rnorm(n), rnorm(n))
view <- function(p, loads, noise) {
  W <- matrix(0, 4, p)
  for (k in names(loads)) { idx <- sample(p, loads[[k]][1] * p); W[as.integer(k), idx] <- rnorm(length(idx), 0, loads[[k]][2]) }
  F %*% W + matrix(rnorm(n * p, 0, noise), n)
}
Z <- lapply(list(RNA = view(3000, list("1" = c(.05, 1), "2" = c(.1, 1), "3" = c(.3, 1.5)), 1),
                 Protein = view(100, list("1" = c(.3, 1), "4" = c(.3, 1)), .8),
                 Methylation = view(1000, list("1" = c(.1, .8), "2" = c(.1, .8)), 1)), scale)
pc1 <- function(X) prcomp(X)$x[, 1]
ctrue <- function(z) round(abs(cor(z, F)), 2)

cat("1. Naive concatenation PC1 |cor| with F1..F4:", ctrue(pc1(do.call(cbind, Z))), " (RNA-only F3 wins)\n")
blocks <- lapply(Z, function(X) X / svd(X, nu = 0, nv = 0)$d[1])        # MFA block weighting
f1 <- pc1(do.call(cbind, blocks))
cat("2. Block-scaled (MFA) factor 1 |cor| with F1..F4:", ctrue(f1), "\n")
cat(sprintf("   ARI vs subtype: naive %.2f, MFA %.2f\n",
            adjustedRandIndex(subtype, kmeans(pc1(do.call(cbind, Z)), 2, nstart = 10)$cluster),
            adjustedRandIndex(subtype, kmeans(f1, 2, nstart = 10)$cluster)))

# 3. CCA overfitting: train 100 / test 50
rp <- prcomp(Z$RNA)$x[, 1:20]; tr <- sample(n) <= 100
for (lab in c("all 100 proteins", "top 10 protein PCs")) {
  Y <- if (lab == "all 100 proteins") Z$Protein else prcomp(Z$Protein)$x[, 1:10]
  colnames(Y) <- paste0("y", seq_len(ncol(Y)))
  cc <- cancor(rp[tr, ], Y[tr, ])                       # drops collinear columns when p >= n
  ky <- rownames(cc$ycoef)
  u <- scale(rp[!tr, ], cc$xcenter, FALSE) %*% cc$xcoef[, 1]
  v <- scale(Y[!tr, ky, drop = FALSE], cc$ycenter[ky], FALSE) %*% cc$ycoef[, 1]
  cat(sprintf("3. CCA %-20s train r = %.2f, held-out r = %.2f\n", lab, cc$cor[1], cor(u, v)))
}

# 4. Fused similarity networks + spectral clustering
aff <- function(X, k = 20) { P <- prcomp(X)$x[, 1:10]; D <- as.matrix(dist(P)); s <- apply(D, 1, function(d) sort(d)[k + 1])
  W <- exp(-D^2 / outer(s, s)); W / rowSums(W) }
spectral <- function(W) { W <- (W + t(W)) / 2; L <- diag(1 / sqrt(rowSums(W))) %*% W %*% diag(1 / sqrt(rowSums(W)))
  e <- eigen(L, symmetric = TRUE)$vectors[, 1:2]; kmeans(e / sqrt(rowSums(e^2)), 2, nstart = 20)$cluster }
A <- lapply(Z, aff); fused <- Reduce(`+`, A) / 3
for (i in 1:10) fused <- 0.5 * fused + 0.5 * Reduce(`+`, lapply(A, function(a) a %*% fused %*% t(a))) / 3
for (nm in c(names(A), "FUSED")) cat(sprintf("4. spectral ARI %-12s %.2f\n", nm, adjustedRandIndex(subtype, spectral(if (nm == "FUSED") fused else A[[nm]]))))

if (requireNamespace("MOFA2", quietly = TRUE)) {
  # mofa <- MOFA2::create_mofa(lapply(Z, t)); opts <- MOFA2::get_default_model_options(mofa); opts$num_factors <- 5
  # mofa <- MOFA2::prepare_mofa(mofa, model_options = opts); mofa <- MOFA2::run_mofa(mofa)
  # MOFA2::plot_variance_explained(mofa)
  cat("(MOFA2 installed: see the commented code)\n")
} else cat("(MOFA2 not installed: BiocManager::install('MOFA2'))\n")
