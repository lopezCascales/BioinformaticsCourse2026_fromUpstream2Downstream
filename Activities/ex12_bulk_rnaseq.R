# Chapter 12 — Bulk RNA-seq DE in R: what DESeq2 does, built from base R + MASS
# Run: Rscript ex12_bulk_rnaseq.R
# Core: MASS::glm.nb per gene (no dispersion shrinkage) on 1,500 genes.
# Optional (if installed): DESeq2, edgeR, limma — the real tools, same data.
suppressPackageStartupMessages(library(MASS))
set.seed(12)
G <- 1500
meta <- data.frame(condition = factor(rep(c("ctrl", "treat"), each = 6)),
                   batch = factor(rep(rep(c("b1", "b2"), each = 3), 2)), row.names = sprintf("S%02d", 1:12))
base <- rlnorm(G, 4, 1.8)
true_lfc <- numeric(G); de <- sample(G, 150); true_lfc[de] <- sample(c(-1, 1), 150, TRUE) * runif(150, 0.5, 2.5)
batch_lfc <- rnorm(G, 0, 0.5); disp <- 0.04 + 2 / base; sf_true <- runif(12, 0.6, 1.6)
mu <- t(sf_true * t(2^(log2(base) + outer(true_lfc, meta$condition == "treat") + outer(batch_lfc, meta$batch == "b2"))))
counts <- matrix(rnbinom(G * 12, size = 1 / disp, mu = mu), G, dimnames = list(paste0("g", 1:G), rownames(meta)))

# 1. Pre-filter --------------------------------------------------------------------
keep <- rowSums(counts >= 10) >= 3
cts <- counts[keep, ]; truth <- (true_lfc != 0)[keep]
cat("1. Genes kept:", sum(keep), "/", G, "\n")

# 2. Median-of-ratios size factors -----------------------------------------------------
pos <- rowSums(cts == 0) == 0
lg <- rowMeans(log(cts[pos, ]))
sf <- apply(cts[pos, ], 2, function(x) exp(median(log(x) - lg)))
cat(sprintf("2. Size factors vs truth: r = %.3f\n", cor(sf, sf_true)))

# 3. Per-gene NB GLM with offset (Wald test on the condition coefficient) ---------------
fit_gene <- function(y, design) {
  f <- tryCatch(suppressWarnings(glm.nb(as.formula(paste("y ~", design, "+ offset(log(sf))")),
                                        data = cbind(meta, y = y))), error = function(e) NULL)
  if (is.null(f)) return(c(lfc = NA, p = NA, theta = NA))
  co <- summary(f)$coefficients["conditiontreat", ]
  c(lfc = co[["Estimate"]] / log(2), p = co[["Pr(>|z|)"]], theta = f$theta)
}
score <- function(r, label) {
  padj <- p.adjust(r[, "p"], "BH"); sig <- !is.na(padj) & padj < 0.05
  cat(sprintf("   %-26s significant=%4d TP=%4d FP=%3d observed FDR=%.3f power=%.2f\n", label, sum(sig),
              sum(sig & truth), sum(sig & !truth), sum(sig & !truth) / max(sum(sig), 1), sum(sig & truth) / sum(truth)))
  padj
}
cat("3. Per-gene glm.nb (gene-wise dispersion, no shrinkage):\n")
t0 <- Sys.time()
r_b <- t(apply(cts, 1, fit_gene, design = "batch + condition"))
r_nb <- t(apply(cts, 1, fit_gene, design = "condition"))
padj <- score(r_b, "~ batch + condition"); invisible(score(r_nb, "~ condition"))
cat(sprintf("   (%.0f s for %d genes x 2 models)\n", as.numeric(Sys.time() - t0, units = "secs"), nrow(cts)))
cat("   p-value histogram:", hist(r_b[, "p"], breaks = seq(0, 1, 0.1), plot = FALSE)$counts, "\n")
low <- base[keep] < 50
hi <- base[keep] > 1000
cat(sprintf("   dispersion estimated (true): low-count genes %.3f (%.3f), high-count %.3f (%.3f)\n",
            median(1 / r_b[low, "theta"], na.rm = TRUE), median(disp[keep][low]),
            median(1 / r_b[hi, "theta"], na.rm = TRUE), median(disp[keep][hi])))
cat("   -> with 12 samples the gene-wise ML dispersion is biased LOW, so variance is underestimated\n",
    "     and the observed FDR is far above 5%. DESeq2/edgeR fix this by SHRINKING dispersions towards\n",
    "     the mean-dispersion trend (empirical Bayes) -- the single most important idea in these tools.\n")
cat(sprintf("   LFC RMSE vs truth: all %.3f, low-count %.3f  <- why DESeq2 shrinks LFCs (apeglm/ashr)\n",
            sqrt(mean((r_b[, "lfc"] - true_lfc[keep])^2, na.rm = TRUE)),
            sqrt(mean((r_b[low, "lfc"] - true_lfc[keep][low])^2, na.rm = TRUE))))

# 4. The real tools (optional) ------------------------------------------------------------
if (requireNamespace("DESeq2", quietly = TRUE)) {
  dds <- DESeq2::DESeqDataSetFromMatrix(cts, meta, ~ batch + condition)
  dds <- DESeq2::DESeq(dds, quiet = TRUE)
  res <- DESeq2::results(dds, contrast = c("condition", "treat", "ctrl"), alpha = 0.05)
  print(summary(res))
  # shrunken LFC: DESeq2::lfcShrink(dds, coef = "condition_treat_vs_ctrl", type = "apeglm")
  # VST for PCA:  DESeq2::plotPCA(DESeq2::vst(dds), intgroup = c("condition", "batch"))
} else cat("4. (DESeq2 not installed: BiocManager::install('DESeq2') to compare)\n")
if (requireNamespace("edgeR", quietly = TRUE) && requireNamespace("limma", quietly = TRUE)) {
  y <- edgeR::DGEList(cts); y <- edgeR::normLibSizes(y)
  design <- model.matrix(~ batch + condition, meta)
  v <- limma::voom(y, design); fit <- limma::eBayes(limma::lmFit(v, design))
  print(limma::topTable(fit, coef = "conditiontreat", number = 5))
}

# YOUR TURN: 2 replicates per group; feed TPM; compare glm.nb vs DESeq2 dispersions (shrinkage!).
