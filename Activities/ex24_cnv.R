# Chapter 24 — Exome CNV calling from read depth (base R)
# Run: Rscript ex24_cnv.R
# Optional real-data tools: ExomeDepth (CRAN), panelcn.MOPS / cn.mops / DNAcopy (Bioconductor)

set.seed(24)
E <- 600; N_REF <- 20
exon_len <- sample(100:399, E, TRUE)
gc <- pmin(pmax(rnorm(E, 0.5, 0.08), 0.3), 0.75)
capture <- rlnorm(E, 0, 0.35)
TRUE_CN <- rep(2, E); TRUE_CN[201:208] <- 1; TRUE_CN[451:462] <- 3   # 1-based exon index

sample_depth <- function(depth, gc_strength, cn = rep(2, E)) {
  gc_bias <- exp(-gc_strength * (gc - 0.5)^2 / 0.01)
  mu <- depth * capture * exon_len / 50 * gc_bias * cn / 2
  rnbinom(E, size = 300, mu = mu)
}
refs <- sapply(1:N_REF, function(i) sample_depth(runif(1, 60, 140), runif(1, 0.1, 0.6)))
test <- sample_depth(90, 0.5, TRUE_CN)

# 1. Normalise: library size + GC (decile median) ------------------------------------
gc_bin <- cut(gc, quantile(gc, 0:10 / 10), include.lowest = TRUE)
normalise <- function(x) {
  x <- x / sum(x) * 1e6
  x / ave(x, gc_bin, FUN = median) * median(x)
}
R <- apply(refs, 2, normalise); Tn <- normalise(test)

# 2. Best-correlated references ---------------------------------------------------------
cors <- apply(R, 2, function(r) cor(log1p(Tn), log1p(r)))
best <- order(cors, decreasing = TRUE)[1:10]
ref_med <- apply(R[, best], 1, median)
ref_sd <- apply(log2(R[, best] / ref_med), 1, sd)
log2r <- log2(Tn / ref_med)
z <- log2r / pmax(ref_sd, 0.05)

# 3. Run-length caller -------------------------------------------------------------------
state <- ifelse(z < -3 & log2r < -0.6, -1, ifelse(z > 3 & log2r > 0.4, 1, 0))
r <- rle(state); ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1
keep <- r$values != 0 & r$lengths >= 3
calls <- data.frame(type = ifelse(r$values[keep] < 0, "DEL", "DUP"),
                    first_exon = starts[keep], last_exon = ends[keep], n_exons = r$lengths[keep])
calls$mean_log2r <- round(mapply(function(a, b) mean(log2r[a:b]), calls$first_exon, calls$last_exon), 2)
calls$copy_number <- round(2 * 2^calls$mean_log2r)
print(calls)

# 4. Simplified CBS ------------------------------------------------------------------------
cbs <- function(x, lo = 1, hi = length(x), min_size = 3, t_crit = 8, out = list()) {
  seg <- x[lo:hi]; n <- length(seg)
  if (n < 2 * min_size) return(c(out, list(c(lo, hi, round(mean(seg), 2)))))
  cs <- c(0, cumsum(seg)); total <- cs[n + 1]
  sd <- median(abs(diff(seg))) / 0.6745 / sqrt(2) + 1e-9
  best <- c(t = 0, i = NA, j = NA)
  for (i in 0:(n - min_size)) {
    j <- (i + min_size):n; n_in <- j - i; n_out <- n - n_in
    ok <- n_out >= 1; if (!any(ok)) next
    j <- j[ok]; n_in <- n_in[ok]; n_out <- n_out[ok]
    t <- abs((cs[j + 1] - cs[i + 1]) / n_in - (total - (cs[j + 1] - cs[i + 1])) / n_out) /
         (sd * sqrt(1 / n_in + 1 / n_out))
    k <- which.max(t)
    if (t[k] > best["t"]) best <- c(t = t[k], i = i, j = j[k])
  }
  if (is.na(best["i"]) || best["t"] < t_crit) return(c(out, list(c(lo, hi, round(mean(seg), 2)))))
  cuts <- c(0, best["i"], best["j"], n)
  for (k in 1:3) if (cuts[k + 1] > cuts[k])
    out <- cbs(x, lo + cuts[k], lo + cuts[k + 1] - 1, min_size, t_crit, out)
  out
}
segs <- do.call(rbind, cbs(log2r))
colnames(segs) <- c("first_exon", "last_exon", "mean_log2r")
cat("\nCBS segments with |mean log2R| > 0.35 (1-based exons):\n")
print(segs[abs(segs[, 3]) > 0.35, , drop = FALSE])

# With packages (not run here):
# DNAcopy::segment(DNAcopy::CNA(log2r, rep(1, E), seq_len(E)))       # real CBS
# ExomeDepth: new("ExomeDepth", test = test, reference = rowSums(refs[, best]), formula = "cbind(test, reference) ~ 1")

# YOUR TURN: skip GC correction; use all 20 references; shrink the deletion to 1 exon.
