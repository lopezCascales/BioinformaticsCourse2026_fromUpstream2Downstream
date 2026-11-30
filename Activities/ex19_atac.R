# Chapter 19 — ATAC-seq QC and peak calling from a fragments table (base R)
# Run: Rscript ex19_atac.R      (the Python version writes a real BAM and runs deepTools)
# Real tools: ATACseqQC, ChrAccR (R); MACS3, Genrich (CLI); DiffBind/csaw for differential accessibility
set.seed(19)
L <- 2e6; tss <- sort(sample(2e4:(L - 2e4), 300)); strand <- sample(c("+", "-"), 300, TRUE)
open_tss <- runif(300) < 0.7; enh <- sort(sample(2e4:(L - 2e4), 500)); sites <- c(tss[open_tss], enh)
make <- function(n_nfr = 150, n_bg = 75000) {
  nfr <- do.call(rbind, lapply(sites, function(c) { k <- rpois(1, n_nfr); ln <- pmax(50, round(rnorm(k, 70, 20)))
    data.frame(start = round(c + rnorm(k, 0, 60) - ln / 2), len = ln) }))
  nn <- sample(1:3, n_bg, TRUE, c(.6, .3, .1))
  bg <- data.frame(start = sample(L - 1000, n_bg, TRUE), len = pmax(120, round(rnorm(n_bg, nn * 185 + 10, 25))))
  rbind(nfr, bg)
}
qc <- function(fr, label) {
  ins <- sort(c(fr$start + 4, fr$start + fr$len - 5))                     # Tn5 shift
  prof <- numeric(4001)
  for (i in seq_along(tss)) { r <- ins[ins >= tss[i] - 2000 & ins <= tss[i] + 2000] - tss[i]
    if (strand[i] == "-") r <- -r; tb <- tabulate(r + 2001, 4001); prof <- prof + tb }
  sm <- stats::filter(prof, rep(1 / 50, 50)); tsse <- max(sm[1900:2100], na.rm = TRUE) / mean(c(prof[1:100], prof[3902:4001]))
  bins <- tabulate(ins %/% 200 + 1, L / 200 + 1); lam <- pmax(mean(bins), stats::filter(bins, rep(1 / 50, 50)), na.rm = TRUE)
  lam[is.na(lam)] <- mean(bins)
  q <- p.adjust(ppois(bins - 1, lam, lower.tail = FALSE), "BH"); pk <- which(q < 0.01)
  frip <- sum(bins[pk]) / length(ins)
  rec <- mean(vapply(sites, function(c) (c %/% 200 + 1) %in% pk | (c %/% 200) %in% pk | (c %/% 200 + 2) %in% pk, TRUE))
  cat(sprintf("%-14s NFR %.0f%% | TSS enrichment %.1f | peak bins %d | FRiP %.2f | open sites recovered %.0f%%\n",
              label, 100 * mean(fr$len < 100), tsse, length(pk), frip, 100 * rec))
}
qc(make(150, 75000), "good library")
qc(make(40, 200000), "poor library")
cat("ENCODE ATAC targets: TSS enrichment > 7 (GRCh38 RefSeq), FRiP > 0.3, NFR + mono-nucleosome peaks visible\n")
