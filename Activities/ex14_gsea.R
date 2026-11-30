# Chapter 14 — GSEA from scratch in base R (ES, gene-set permutation, NES, pooled-null FDR)
# Run: Rscript ex14_gsea.R       Optional: fgsea (Bioconductor) for comparison
set.seed(14)
G <- 10000; genes <- sprintf("G%05d", 0:(G - 1))
stat <- setNames(rnorm(G), genes)
sets <- lapply(1:150, function(i) sample(genes, sample(20:299, 1))); names(sets) <- sprintf("NULL_%03d", 1:150)
sets$STRONG_UP <- sample(genes, 80); sets$BROAD_DOWN <- sample(genes, 200)
stat[sets$STRONG_UP[1:30]] <- stat[sets$STRONG_UP[1:30]] + 4
stat[sets$BROAD_DOWN] <- stat[sets$BROAD_DOWN] - 0.6
rnk <- sort(stat, decreasing = TRUE); r <- unname(rnk)

es <- function(in_set, p = 1) {
  w <- abs(r)^p
  rs <- cumsum(ifelse(in_set, w / sum(w[in_set]), -1 / sum(!in_set)))
  rs[which.max(abs(rs))]
}

n_perm <- 300
t0 <- Sys.time()
res <- do.call(rbind, lapply(names(sets), function(nm) {
  m <- names(rnk) %in% sets[[nm]]; obs <- es(m); n <- sum(m)
  null <- replicate(n_perm, { pm <- logical(G); pm[sample.int(G, n)] <- TRUE; es(pm) })
  pos <- mean(null[null >= 0]); neg <- mean(abs(null[null < 0]))
  same <- if (obs >= 0) null[null >= 0] else null[null < 0]
  data.frame(term = nm, size = n, ES = round(obs, 3), NES = round(obs / ifelse(obs >= 0, pos, neg), 2),
             pvalue = (sum(abs(same) >= abs(obs)) + 1) / (length(same) + 1),
             null_nes = I(list(ifelse(null >= 0, null / pos, null / neg))))
}))
null_all <- unlist(res$null_nes)
res$FDR_gsea <- vapply(res$NES, function(x) {
  if (x >= 0) min(1, mean(null_all[null_all >= 0] >= x) / mean(res$NES[res$NES >= 0] >= x))
  else min(1, mean(null_all[null_all < 0] <= x) / mean(res$NES[res$NES < 0] <= x))
}, numeric(1))
res$padj_BH_nominal <- p.adjust(res$pvalue, "BH")
res <- res[order(res$pvalue), setdiff(names(res), "null_nes")]
print(head(res, 5), row.names = FALSE)
cat(sprintf("(%.0f s)\n", as.numeric(Sys.time() - t0, units = "secs")))

hits <- names(rnk)[abs(rnk) > 2.58]
for (nm in c("STRONG_UP", "BROAD_DOWN")) {
  k <- length(intersect(sets[[nm]], hits)); K <- length(sets[[nm]])
  cat(sprintf("ORA %-10s overlap %d/%d p = %.2e | GSEA FDR = %.3f\n", nm, k, K,
              phyper(k - 1, K, G - K, length(hits), lower.tail = FALSE), res$FDR_gsea[res$term == nm]))
}
stopifnot(res$FDR_gsea[res$term == "BROAD_DOWN"] < 0.05, res$FDR_gsea[res$term == "STRONG_UP"] < 0.05)

if (requireNamespace("fgsea", quietly = TRUE)) {
  fg <- fgsea::fgsea(sets, rnk, minSize = 10, maxSize = 500)
  print(fg[fg$pathway %in% c("STRONG_UP", "BROAD_DOWN"), c("pathway", "NES", "padj")])
} else cat("(fgsea not installed: BiocManager::install('fgsea') — multilevel method gives exact small p-values)\n")
# YOUR TURN: p = 0 (unweighted KS); rank by log2FoldChange; GSVA::gsva for per-sample scores.
