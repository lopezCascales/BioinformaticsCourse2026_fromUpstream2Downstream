# Chapter 13 — ORA from scratch in base R; the background trap. Run: Rscript ex13_ora.R
# Optional: clusterProfiler::enricher(gene, universe = ..., TERM2GENE = ...) (Bioconductor)
set.seed(13)
genome <- sprintf("G%05d", 0:19999)
expressed <- runif(20000) < 0.5
sets <- list()
for (s in 1:300) sets[[sprintf("NULL_%03d", s)]] <- sample(genome, sample(15:399, 1))
for (s in 1:20) sets[[sprintf("TISSUE_%02d", s)]] <- sample(genome[expressed], 400)
for (s in 1:5) sets[[paste0("TRUE_", s)]] <- sample(genome[expressed], 120)
w <- ifelse(expressed, 1, 0)
w[genome %in% unlist(sets[paste0("TRUE_", 1:5)]) & expressed] <- 4
de <- sample(genome, 1500, prob = w)

ora <- function(de, universe, sets, min_size = 10, max_size = 500) {
  de <- intersect(de, universe); N <- length(universe); n <- length(de)
  res <- do.call(rbind, lapply(names(sets), function(nm) {
    S <- intersect(sets[[nm]], universe); K <- length(S)
    if (K < min_size || K > max_size) return(NULL)
    k <- length(intersect(S, de))
    data.frame(term = nm, set_size = K, overlap = k, expected = round(K * n / N, 1),
               pvalue = phyper(k - 1, K, N - K, n, lower.tail = FALSE))   # P(X >= k)
  }))
  res$padj <- p.adjust(res$pvalue, "BH")
  res[order(res$pvalue), ]
}

# hypergeometric == one-sided Fisher
U <- genome[expressed]; S <- intersect(sets$TRUE_1, U); D <- intersect(de, U)
k <- length(intersect(S, D)); K <- length(S); n <- length(D); N <- length(U)
tab <- matrix(c(k, n - k, K - k, N - K - n + k), 2)
stopifnot(isTRUE(all.equal(phyper(k - 1, K, N - K, n, lower.tail = FALSE),
                           fisher.test(tab, alternative = "greater")$p.value)))
cat("1. hypergeometric p == Fisher exact p ✓\n\n2. Significant terms by background:\n")
for (bg in c("genome", "expressed")) {
  r <- ora(de, if (bg == "genome") genome else U, sets)
  sig <- r$term[r$padj < 0.05]
  cat(sprintf("   %-10s %3d significant: %s\n", bg, length(sig), paste(names(table(sub("_.*", "", sig))), table(sub("_.*", "", sig)), collapse = " ")))
}
print(head(ora(de, U, sets), 6), row.names = FALSE)

if (requireNamespace("clusterProfiler", quietly = TRUE)) {
  t2g <- data.frame(term = rep(names(sets), lengths(sets)), gene = unlist(sets))
  e <- clusterProfiler::enricher(de, universe = U, TERM2GENE = t2g, pvalueCutoff = 1, qvalueCutoff = 1)
  print(head(as.data.frame(e)[, c("ID", "GeneRatio", "BgRatio", "p.adjust")]))
} else cat("\n(clusterProfiler not installed: skipping comparison)\n")
# YOUR TURN: gene-length bias (goseq); min/max set size; compare with g:Profiler / Enrichr / POKEMONeHub.
