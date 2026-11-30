# Chapter 22 — Sort or hash? (R). Run: Rscript ex22_sort_vs_hash.R
# Requires: data.table (CRAN)
library(data.table)
set.seed(22)
tm <- function(label, expr) {
  t <- system.time(res <- force(expr))[["elapsed"]]
  cat(sprintf("  %-48s %8.1f ms\n", label, 1000 * t)); invisible(res)
}

cat("1. Membership: 100k known IDs, 10k queries\n")
known_int <- sample(1e7, 1e5); q_int <- sample(1e7, 1e4, TRUE)
known <- paste0("rs", known_int); q <- paste0("rs", q_int)
env <- new.env(hash = TRUE, size = 2e5); for (k in known) assign(k, TRUE, envir = env)
a <- tm("%in% (builds a hash table internally)", sum(q %in% known))
b <- tm("environment as hash map (exists())", sum(vapply(q, exists, logical(1), envir = env, inherits = FALSE)))
ks <- sort(known_int)
c <- tm("sorted integers + binary search (findInterval)",
        { i <- findInterval(q_int, ks); sum(i > 0 & ks[pmax(i, 1)] == q_int) })
stopifnot(a == b, b == c)
tm("naive loop with any(x == known) (first 300)", sum(vapply(q[1:300], function(x) any(x == known), logical(1))))

cat("\n2. Unique reads (300k, ~30% duplicates)\n")
pool <- vapply(1:210000, function(i) paste(sample(c("A", "C", "G", "T"), 50, TRUE), collapse = ""), "")
reads <- c(pool, sample(pool, 90000, TRUE))
u1 <- tm("length(unique())  (hash)", length(unique(reads)))
u2 <- tm("sort + compare neighbours", { s <- sort(reads, method = "radix"); 1 + sum(s[-1] != s[-length(s)]) })
stopifnot(u1 == u2)

cat("\n3. k-mer counting (k = 11, 1 Mb)\n")
x <- sample(0:3, 1e6, TRUE); K <- 11; n <- length(x) - K + 1
idx <- tm("2-bit rolling integer encoding", { v <- numeric(n); for (j in 1:K) v <- v * 4 + x[j:(j + n - 1)]; v })
cnt <- tm("tabulate (array of 4^K bins)", tabulate(idx + 1, nbins = 4^K))
cnt2 <- tm("table() on integers (sort-based)", table(idx))
stopifnot(max(cnt) == max(cnt2))

cat("\n4. Join 200k variants with 1M-row annotation\n")
ann <- data.table(id = sample(5e6, 1e6), score = runif(1e6))
v <- data.table(id = c(sample(ann$id, 150000, TRUE), sample(5e6 + 1:1e6, 50000)))
j1 <- tm("base merge()", merge(v, ann, by = "id"))
j2 <- tm("data.table join (hash/radix on the fly)", ann[v, on = "id", nomatch = NULL])
setkey(ann, id)
j3 <- tm("data.table keyed join (pre-sorted = merge join)", ann[v, nomatch = NULL])
stopifnot(nrow(j1) == nrow(j2), nrow(j2) == nrow(j3))

cat("\n5. Vectorise: GC fraction in 1 kb windows\n")
b <- sample(c("A", "C", "G", "T"), 1e6, TRUE)
g1 <- tm("loop over windows", vapply(seq(1, 1e6, 1000), function(i) mean(b[i:(i + 999)] %in% c("G", "C")), 0))
g2 <- tm("matrix + colMeans", colMeans(matrix(b %in% c("G", "C"), nrow = 1000)))
stopifnot(isTRUE(all.equal(g1, g2)))

# YOUR TURN: profile with Rprof() / profvis; try fastmatch::fmatch; compare object.size() of
# a character vector of IDs vs an integer vector.
