# Chapter 09 — Coordinates, CIGAR, strand, overlaps, indel normalisation (base R)
# Run: Rscript ex09_coordinates.R
# Optional: GenomicRanges (Bioconductor) — 1-based closed.

# 1. Conversions --------------------------------------------------------------
sam_to_bed <- function(pos1, len) c(start = pos1 - 1, end = pos1 - 1 + len)
bed_to_gff <- function(s, e) c(start = s + 1, end = e)
cat("SAM POS 100, 20 bp -> BED:", sam_to_bed(100, 20), "-> GFF:", bed_to_gff(99, 119), "\n")

# 2. CIGAR -> reference end -----------------------------------------------------
ref_end <- function(pos1, cigar) {
  n <- as.integer(regmatches(cigar, gregexpr("[0-9]+", cigar))[[1]])
  op <- regmatches(cigar, gregexpr("[MIDNSHP=X]", cigar))[[1]]
  pos1 + sum(n[op %in% c("M", "D", "N", "=", "X")]) - 1
}
for (cg in c("50M", "5S20M2I10M3D15M", "10M1000N40M", "3H47M"))
  cat(sprintf("  %-18s last ref base (1-based) = %d\n", cg, ref_end(100, cg)))

# 3. Strand-aware promoters (BED) ----------------------------------------------
genes <- data.frame(name = c("geneA", "geneB", "geneC", "geneD"),
                    start = c(1000, 5000, 300, 9000), end = c(3000, 8000, 900, 12000),
                    strand = c("+", "-", "+", "-"))
genes$tss <- ifelse(genes$strand == "+", genes$start, genes$end - 1)
genes$prom_start <- pmax(0, ifelse(genes$strand == "+", genes$tss - 2000, genes$tss - 500 + 1))
genes$prom_end   <- ifelse(genes$strand == "+", genes$tss + 500, genes$tss + 2000 + 1)
print(genes)

# 4. Overlaps --------------------------------------------------------------------
ov_half <- function(a, b) a[1] < b[2] && b[1] < a[2]
ov_closed <- function(a, b) a[1] <= b[2] && b[1] <= a[2]
cat("\n[10,20) vs [20,30):", ov_half(c(10, 20), c(20, 30)),
    "| [10,20] vs [20,30]:", ov_closed(c(10, 20), c(20, 30)), "\n")

set.seed(9)
ps <- sort(sample(0:2e6, 20000)); peaks <- cbind(ps, ps + sample(100:999, 20000, TRUE))
fs <- sort(sample(0:2e6, 2000)); feats <- cbind(fs, fs + sample(1000:19999, 2000, TRUE))
sweep <- function(feats, peaks) {
  max_len <- max(peaks[, 2] - peaks[, 1]); starts <- peaks[, 1]
  sum(vapply(seq_len(nrow(feats)), function(i) {
    lo <- findInterval(feats[i, 1] - max_len - 1, starts) + 1
    hi <- findInterval(feats[i, 2] - 1, starts)
    if (hi < lo) return(0L)
    sum(peaks[lo:hi, 2] > feats[i, 1])
  }, integer(1)))
}
print(system.time(n <- sweep(feats, peaks)))
cat("Overlapping pairs:", n, "\n")
sub <- feats[1:100, , drop = FALSE]
brute <- sum(vapply(1:100, function(i) sum(peaks[, 1] < sub[i, 2] & sub[i, 1] < peaks[, 2]), integer(1)))
stopifnot(brute == sweep(sub, peaks)); cat("sweep == brute force on 100 features: OK\n")

if (requireNamespace("GenomicRanges", quietly = TRUE)) {
  # GRanges is 1-based closed: BED start + 1
  gp <- GenomicRanges::GRanges("chr1", IRanges::IRanges(peaks[, 1] + 1, peaks[, 2]))
  gf <- GenomicRanges::GRanges("chr1", IRanges::IRanges(feats[, 1] + 1, feats[, 2]))
  cat("GenomicRanges::countOverlaps total:", sum(GenomicRanges::countOverlaps(gf, gp)), "\n")
} else cat("(GenomicRanges not installed: skipping)\n")

# 5. Indel normalisation ----------------------------------------------------------
REF <- strsplit("CTGGAAAATCAGTCAGTCAGTTTA", "")[[1]]   # REF[1] is position 1
normalise <- function(pos, ref, alt) {
  r <- strsplit(ref, "")[[1]]; a <- strsplit(alt, "")[[1]]
  stopifnot(identical(REF[pos:(pos + length(r) - 1)], r))   # REF must match the genome
  while (length(r) > 1 && length(a) > 1 && tail(r, 1) == tail(a, 1)) { r <- head(r, -1); a <- head(a, -1) }
  while (length(r) > 1 && length(a) > 1 && r[1] == a[1]) { r <- r[-1]; a <- a[-1]; pos <- pos + 1 }
  while (tail(r, 1) == tail(a, 1) && pos > 1) {
    prev <- REF[pos - 1]; r <- c(prev, head(r, -1)); a <- c(prev, head(a, -1)); pos <- pos - 1
  }
  sprintf("%d %s>%s", pos, paste(r, collapse = ""), paste(a, collapse = ""))
}
cat("\nSame deletion, three spellings:\n")
for (v in list(list(4, "GA", "G"), list(7, "AA", "A"), list(6, "AAAT", "AAT")))
  cat(" ", unlist(v), "->", do.call(normalise, v), "\n")
cat("One TCAG unit deleted from a tandem repeat:\n")
for (v in list(list(8, "ATCAG", "A"), list(12, "GTCAG", "G"), list(16, "GTCAG", "G")))
  cat(" ", unlist(v), "->", do.call(normalise, v), "\n")

# 6. Chromosome names ---------------------------------------------------------------
to_ucsc <- function(x) ifelse(x %in% c("MT", "M"), "chrM", ifelse(grepl("^chr", x), x, paste0("chr", x)))
print(to_ucsc(c("1", "X", "MT", "chr2")))
# GenomeInfoDb::seqlevelsStyle(gr) <- "UCSC" does this on GRanges objects.

# YOUR TURN: write gff_to_bed() and test a single-base feature; compare sweep() timing with
# a double loop over the first 100 features.
