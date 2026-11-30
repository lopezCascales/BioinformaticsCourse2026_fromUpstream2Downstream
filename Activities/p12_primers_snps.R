# Problem 12 — Primer pair search + SNPs under primers (base R). Run: Rscript p12_primers_snps.R
set.seed(12)
revcomp <- function(s) paste(rev(strsplit(chartr("ACGT", "TGCA", s), "")[[1]]), collapse = "")

hits <- function(ref, primer, max_mm = 1) {
  r <- strsplit(ref, "")[[1]]; p <- strsplit(primer, "")[[1]]; k <- length(p)
  out <- NULL
  for (i in 1:(length(r) - k + 1)) { mm <- sum(r[i:(i + k - 1)] != p); if (mm <= max_mm) out <- rbind(out, c(start1 = i, mm = mm)) }
  out
}

ref <- paste(sample(c("A", "C", "G", "T"), 3000, TRUE), collapse = "")
fwd <- substr(ref, 401, 422); rev <- revcomp(substr(ref, 701, 721))
fwd_mm <- fwd; substr(fwd_mm, 11, 11) <- if (substr(fwd, 11, 11) != "A") "A" else "C"

fh <- hits(ref, fwd_mm); rh <- hits(ref, revcomp(rev))
prods <- NULL
for (i in seq_len(nrow(fh))) for (j in seq_len(nrow(rh))) {
  s <- fh[i, "start1"]; e <- rh[j, "start1"] + nchar(rev) - 1
  if (s < rh[j, "start1"] && e - s + 1 <= 2000)
    prods <- rbind(prods, data.frame(start1 = s, end1 = e, size = e - s + 1, fwd_mm = fh[i, "mm"], rev_mm = rh[j, "mm"]))
}
print(prods)

snps <- data.frame(pos1 = c(419, 705, 550), rsid = c("rs111", "rs222", "rs333"))
p <- prods[1, ]
fwd_site <- c(p$start1, p$start1 + nchar(fwd) - 1); rev_site <- c(p$end1 - nchar(rev) + 1, p$end1)
for (k in seq_len(nrow(snps))) {
  x <- snps$pos1[k]
  if (x >= fwd_site[1] && x <= fwd_site[2]) cat(snps$rsid[k], "under forward primer,", fwd_site[2] - x, "bp from 3' end",
                                               if (fwd_site[2] - x < 5) "<-- HIGH RISK", "\n")
  if (x >= rev_site[1] && x <= rev_site[2]) cat(snps$rsid[k], "under reverse primer,", x - rev_site[1], "bp from 3' end",
                                               if (x - rev_site[1] < 5) "<-- HIGH RISK", "\n")
}
stopifnot(nrow(prods) == 1, prods$start1 == 401, prods$end1 == 721, prods$size == 321, prods$fwd_mm == 1)
cat("all tests passed\n")
