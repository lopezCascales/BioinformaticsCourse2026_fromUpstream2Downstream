# Chapter 02 — Batch effects: detect, model, correct, and the confounded trap (R)
# Run: Rscript ex02_batch.R
# Core: base R + cluster (CRAN). Optional: limma, sva (Bioconductor).

set.seed(2)
library(cluster)
G <- 1000; N_DE <- 100

simulate <- function(batch, cond) {
  base <- rnorm(G, 8, 2)
  batch_shift <- rnorm(G, 0, 1.2)
  de <- c(rep(1.5, N_DE), rep(0, G - N_DE))
  noise <- matrix(rnorm(G * length(batch), 0, 0.5), G)
  base + outer(batch_shift, batch) + outer(de, cond) + noise
}

r2 <- function(pc, g) summary(lm(pc ~ factor(g)))$r.squared
sil <- function(P, g) mean(silhouette(as.integer(factor(g)), dist(P))[, "sil_width"])

lm_test <- function(Y, D, coef) {          # vectorised per-gene OLS
  n <- nrow(D); p <- ncol(D)
  XtX_inv <- solve(crossprod(D))
  B <- Y %*% D %*% XtX_inv
  resid <- Y - B %*% t(D)
  s2 <- rowSums(resid^2) / (n - p)
  t <- B[, coef] / sqrt(s2 * XtX_inv[coef, coef])
  list(p = 2 * pt(abs(t), n - p, lower.tail = FALSE), B = B)
}

summarise <- function(p, label) {
  sig <- p.adjust(p, "BH") < 0.05
  cat(sprintf("  %-28s TP=%3d/%d  FP=%3d\n", label, sum(sig[1:N_DE]), N_DE, sum(sig[-(1:N_DE)])))
}

# 1. Balanced design ------------------------------------------------------
batch <- rep(0:1, each = 6)
cond  <- rep(c(0, 0, 0, 1, 1, 1), 2)
print(table(condition = cond, batch = batch))
Y <- simulate(batch, cond)

pca <- prcomp(t(Y))
var <- pca$sdev^2 / sum(pca$sdev^2)
cat(sprintf("\nPC1 explains %.0f%% of variance\n", 100 * var[1]))
cat(sprintf("  R2 PC1 ~ batch     = %.2f\n", r2(pca$x[, 1], batch)))
cat(sprintf("  R2 PC1 ~ condition = %.2f\n", r2(pca$x[, 1], cond)))
cat(sprintf("Silhouette by batch (PC1-3): %.2f\n\n", sil(pca$x[, 1:3], batch)))

# 2. Ignore vs model batch --------------------------------------------------
cat("DE at FDR 5%:\n")
p_naive <- apply(Y, 1, function(y) t.test(y[cond == 1], y[cond == 0])$p.value)
summarise(p_naive, "t-test ignoring batch")
D <- cbind(1, batch, cond)
fit <- lm_test(Y, D, coef = 3)
summarise(fit$p, "linear model ~batch+cond")

# 3. Correct for visualisation ---------------------------------------------
Y_corr <- Y - outer(fit$B[, 2], batch)
pc_corr <- prcomp(t(Y_corr))
cat(sprintf("\nAfter correction: silhouette by batch = %.2f, R2 PC1 ~ condition = %.2f\n",
            sil(pc_corr$x[, 1:3], batch), r2(pc_corr$x[, 1], cond)))

if (requireNamespace("limma", quietly = TRUE)) {
  Y_l <- limma::removeBatchEffect(Y, batch = batch, design = model.matrix(~ factor(cond)))
  cat("limma::removeBatchEffect max |diff| vs manual:", signif(max(abs(Y_l - Y_corr)), 3), "\n")
} else cat("(limma not installed: skipping removeBatchEffect)\n")

if (requireNamespace("sva", quietly = TRUE)) {
  Y_cb <- sva::ComBat(Y, batch = batch, mod = model.matrix(~ factor(cond)))
  cat(sprintf("sva::ComBat: silhouette by batch = %.2f\n", sil(prcomp(t(Y_cb))$x[, 1:3], batch)))
} else cat("(sva not installed: skipping ComBat)\n")

# 4. Confounded design -----------------------------------------------------
cat("\nConfounded design (batch == condition):\n")
bc <- rep(0:1, each = 6)
Yc <- simulate(bc, bc)
cat("  design rank =", qr(cbind(1, bc, bc))$rank, "of 3 columns -> not estimable\n")
summarise(apply(Yc, 1, function(y) t.test(y[bc == 1], y[bc == 0])$p.value),
          "t-test (batch+biology mixed)")
Yc_corr <- Yc - outer(rowMeans(Yc[, bc == 1]) - rowMeans(Yc[, bc == 0]), bc)
summarise(apply(Yc_corr, 1, function(y) t.test(y[bc == 1], y[bc == 0])$p.value),
          "after 'correcting' batch")

# Bioconductor DE with batch in the design (not run here):
# dds <- DESeq2::DESeqDataSetFromMatrix(counts, colData, design = ~ batch + condition)
# dds <- DESeq2::DESeq(dds); DESeq2::results(dds, name = "condition_treat_vs_ctrl")

# YOUR TURN
# 1. Partially confounded design (5+1 / 1+5): rank and power?
# 2. Add a variance batch effect; compare mean-centring with ComBat.
# 3. Plot: plot(pca$x[,1:2], col = batch + 1, pch = cond + 16)
