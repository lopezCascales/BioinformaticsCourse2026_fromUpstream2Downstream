# Chapter 07 — Short vs long reads: placement in a duplication, phasing blocks, spanning an SV (base R)
# Run: Rscript ex07_short_vs_long.R
set.seed(7)
L <- 1e6; dup <- list(c(2e5, 2.2e5), c(6e5, 6.2e5)); het <- sort(sample(L, 1000)); del <- c(8e5, 8.03e5)
sim <- function(kind, depth = 30) {
  if (kind == "Illumina") { n <- depth * L / 300; s <- sample(L - 500, n, TRUE); cbind(s, s + round(rnorm(n, 400, 60))) }
  else { ln <- pmax(500, if (kind == "HiFi") round(rnorm(depth * L / 15000, 15000, 3000)) else round(rlnorm(depth * L / 22000, 9.6, 0.7)))
         s <- sample(L - 1e5, length(ln), TRUE); cbind(s, s + ln) }
}
n50 <- function(x) { s <- sort(x, TRUE); s[which(cumsum(s) >= sum(s) / 2)[1]] }
phase_n50 <- function(R, paired) {
  parent <- seq_along(het)
  find <- function(i) { while (parent[i] != i) i <- parent[i]; i }
  for (k in seq_len(nrow(R))) {
    s <- R[k, 1]; e <- R[k, 2]
    cov <- if (paired) c(which(het >= s & het < s + 150), which(het >= e - 150 & het < e)) else which(het >= s & het < e)
    if (length(cov) > 1) for (j in 2:length(cov)) { a <- find(cov[j - 1]); b <- find(cov[j]); if (a != b) parent[a] <- b }
  }
  roots <- vapply(seq_along(het), find, 1)
  blocks <- tapply(het, roots, function(x) max(x) - min(x))
  c(blocks = length(blocks), N50_kb = round(n50(blocks) / 1000, 1))
}
for (kind in c("Illumina", "HiFi", "ONT")) {
  R <- sim(kind)
  inside <- (R[, 1] >= dup[[1]][1] & R[, 2] <= dup[[1]][2]) | (R[, 1] >= dup[[2]][1] & R[, 2] <= dup[[2]][2])
  touch <- (R[, 2] > dup[[1]][1] & R[, 1] < dup[[1]][2]) | (R[, 2] > dup[[2]][1] & R[, 1] < dup[[2]][2])
  ph <- phase_n50(R, kind == "Illumina")
  cat(sprintf("%-9s reads %6d  N50 %6d  unplaceable in dup %3.0f%%  phase blocks %4d (N50 %6.1f kb)  spanning deletion %d\n",
              kind, nrow(R), n50(R[, 2] - R[, 1]), 100 * mean(inside[touch]), ph[1], ph[2],
              sum(R[, 1] < del[1] - 500 & R[, 2] > del[2] + 500)))
}
