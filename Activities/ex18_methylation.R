# Chapter 18 — Bisulfite methylation counts in base R: beta/M, pooled Fisher vs quasi-binomial GLM, window DMRs
# Run: Rscript ex18_methylation.R      Optional: methylKit, DSS, dmrseq, bsseq (Bioconductor)
set.seed(18)
n <- 6000; pos <- sort(sample(2e5, n)); island <- pos > 5e4 & pos < 5.2e4
beta0 <- ifelse(island, 0.05, rbeta(n, 8, 2))
dmrs <- list(c(2e4, 2.1e4), c(5.1e4, 5.18e4), c(1.5e5, 1.506e5)); delta <- numeric(n)
for (d in dmrs) { m <- pos >= d[1] & pos <= d[2]; delta[m] <- ifelse(beta0[m] < 0.5, 0.35, -0.35) }
g <- rep(0:1, each = 4)
cov <- sapply(1:8, function(j) rpois(n, 25 * runif(1, 0.8, 1.2)))
meth <- sapply(1:8, function(j) { b <- pmin(pmax(beta0 + delta * g[j], 0.01), 0.99); rbinom(n, cov[, j], rbeta(n, b * 20, (1 - b) * 20)) })
truth <- delta != 0; keep <- rowSums(cov >= 10) == 8
beta <- (meth + 0.5) / (cov + 1); M <- log2(beta / (1 - beta))
mb <- rowMeans(beta[keep, ]); ext <- mb < 0.1 | mb > 0.9; mid <- mb > 0.4 & mb < 0.6
cat(sprintf("beta var extreme/mid %.4f / %.4f ; M var extreme/mid %.2f / %.2f\n",
            mean(apply(beta[keep, ][ext, ], 1, var)), mean(apply(beta[keep, ][mid, ], 1, var)),
            mean(apply(M[keep, ][ext, ], 1, var)), mean(apply(M[keep, ][mid, ], 1, var))))

idx <- which(keep)
res <- t(vapply(idx, function(i) {
  a <- sum(meth[i, g == 1]); b <- sum(cov[i, g == 1]); c <- sum(meth[i, g == 0]); d <- sum(cov[i, g == 0])
  pf <- fisher.test(matrix(c(a, b - a, c, d - c), 2))$p.value
  pg <- summary(glm(cbind(meth[i, ], cov[i, ] - meth[i, ]) ~ g, family = quasibinomial()))$coefficients[2, 4]
  c(pf, pg, mean(beta[i, g == 1]) - mean(beta[i, g == 0]))
}, numeric(3)))
for (k in 1:2) {
  s <- p.adjust(res[, k], "BH") < 0.05 & abs(res[, 3]) > 0.1
  cat(sprintf("%-28s significant %4d TP %3d FP %4d\n", c("pooled Fisher", "quasi-binomial GLM")[k], sum(s), sum(s & truth[idx]), sum(s & !truth[idx])))
}
win <- pos %/% 500; W <- NULL
for (w in unique(win[keep])) { m <- keep & win == w; if (sum(m) < 3) next
  mm <- colSums(meth[m, , drop = FALSE]); cc <- colSums(cov[m, , drop = FALSE])
  p <- summary(glm(cbind(mm, cc - mm) ~ g, family = quasibinomial()))$coefficients[2, 4]
  W <- rbind(W, data.frame(start = w * 500, end = w * 500 + 500, p = p, db = mean((mm / cc)[g == 1]) - mean((mm / cc)[g == 0]))) }
W$padj <- p.adjust(W$p, "BH"); sig <- W[W$padj < 0.05 & abs(W$db) > 0.1, ]
sig$true <- vapply(seq_len(nrow(sig)), function(r) any(vapply(dmrs, function(d) sig$start[r] < d[2] && d[1] < sig$end[r], TRUE)), TRUE)
cat("Window DMRs:\n"); print(sig, row.names = FALSE)
