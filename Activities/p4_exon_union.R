# Problem 4 — Exonic length per gene (base R). Run: Rscript p4_exon_union.R
gtf <- c(
  'chr1\tsrc\tgene\t100\t500\t.\t+\t.\tgene_id "G1"; gene_name "ALPHA";',
  'chr1\tsrc\texon\t100\t200\t.\t+\t.\tgene_id "G1"; transcript_id "T1";',
  'chr1\tsrc\texon\t300\t400\t.\t+\t.\tgene_id "G1"; transcript_id "T1";',
  'chr1\tsrc\texon\t150\t250\t.\t+\t.\tgene_id "G1"; transcript_id "T2";',
  'chr1\tsrc\texon\t401\t500\t.\t+\t.\tgene_id "G1"; transcript_id "T2";',
  'chr2\tsrc\texon\t10\t10\t.\t-\t.\tgene_id "G2"; transcript_id "T3";',
  'chr2\tsrc\texon\t50\t60\t.\t-\t.\tgene_id "G2"; transcript_id "T3";',
  '# a comment line')

merge_iv <- function(s, e) {            # 1-based closed, merges book-ended intervals
  o <- order(s, e); s <- s[o]; e <- e[o]
  out_s <- s[1]; out_e <- e[1]
  for (k in seq_along(s)[-1]) {
    n <- length(out_e)
    if (s[k] <= out_e[n] + 1) out_e[n] <- max(out_e[n], e[k])
    else { out_s <- c(out_s, s[k]); out_e <- c(out_e, e[k]) }
  }
  cbind(start = out_s, end = out_e)
}

x <- read.delim(text = gtf[!startsWith(gtf, "#")], header = FALSE, quote = "")
x <- x[x$V3 == "exon", ]
x$gene <- sub('.*gene_id "([^"]+)".*', "\\1", x$V9)
res <- t(sapply(split(x, x$gene), function(d) {
  m <- merge_iv(d$V4, d$V5); c(n_exons = nrow(d), merged_length = sum(m[, 2] - m[, 1] + 1))
}))
print(res)

stopifnot(nrow(merge_iv(c(10, 21), c(20, 30))) == 1, nrow(merge_iv(c(10, 22), c(20, 30))) == 2)
stopifnot(res["G1", "merged_length"] == 352, res["G2", "merged_length"] == 12)
cat("all tests passed\n")
# Bioconductor: GenomicFeatures::exonsBy(txdb, "gene") |> GenomicRanges::reduce() |> width() |> sum()
