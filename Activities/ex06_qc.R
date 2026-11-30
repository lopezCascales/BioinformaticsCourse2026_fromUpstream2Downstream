# Chapter 06 — Read QC and sex check (base R)
# Run: Rscript ex06_qc.R      (run ex06_qc.py first to create data/R1.fastq.gz)
# Optional: ShortRead / Rsamtools (Bioconductor) for real data.

set.seed(6)
ADAPTER12 <- "AGATCGGAAGAG"

read_fastq <- function(path, n = Inf) {
  l <- readLines(gzfile(path), n = if (is.finite(n)) 4 * n else -1L)
  stopifnot(length(l) %% 4 == 0)
  data.frame(id = l[c(TRUE, FALSE, FALSE, FALSE)],
             seq = l[c(FALSE, TRUE, FALSE, FALSE)],
             qual = l[c(FALSE, FALSE, FALSE, TRUE)], stringsAsFactors = FALSE)
}

phred <- function(q) utf8ToInt(q) - 33L

qc_report <- function(fq, label) {
  lens <- nchar(fq$seq)
  qmat <- t(vapply(fq$qual, function(q) { v <- phred(q); length(v) <- max(lens); v },
                   numeric(max(lens)), USE.NAMES = FALSE))
  per_pos <- colMeans(qmat, na.rm = TRUE)
  gc <- nchar(gsub("[AT]", "", fq$seq)) / pmax(lens, 1)
  cat(sprintf("\n[%s] reads=%d  length %d-%d\n", label, nrow(fq), min(lens), max(lens)))
  cat("  mean Q at 1/50/100/150:", paste(sprintf("%.1f", per_pos[c(1, 50, 100, 150)]), collapse = " / "), "\n")
  cat(sprintf("  reads with adapter: %.1f%%  GC: %.1f%%  duplicated: %.1f%%\n",
              100 * mean(grepl(ADAPTER12, fq$seq, fixed = TRUE)), 100 * mean(gc),
              100 * (1 - length(unique(fq$seq)) / nrow(fq))))
}

trim_one <- function(s, q, window = 4, min_q = 20, min_len = 36) {
  pos <- regexpr(ADAPTER12, s, fixed = TRUE)
  if (pos > 0) { s <- substr(s, 1, pos - 1); q <- substr(q, 1, pos - 1) }
  v <- phred(q)
  if (length(v) >= window) {
    wm <- stats::filter(v, rep(1 / window, window), sides = 1)[window:length(v)]
    bad <- which(wm < min_q)
    if (length(bad)) { cut <- bad[1] - 1; s <- substr(s, 1, cut); q <- substr(q, 1, cut) }
  }
  if (nchar(s) >= min_len) c(s, q) else NULL
}

if (!file.exists("data/R1.fastq.gz")) stop("Run ex06_qc.py first to simulate the FASTQ files")
fq <- read_fastq("data/R1.fastq.gz")
qc_report(fq, "raw R1")

tr <- Filter(Negate(is.null), Map(trim_one, fq$seq, fq$qual))
fq_t <- data.frame(id = NA, seq = vapply(tr, `[`, "", 1), qual = vapply(tr, `[`, "", 2))
qc_report(fq_t, "trimmed R1")
cat("  discarded:", nrow(fq) - nrow(fq_t), "\n")

# Sex check -------------------------------------------------------------------
declared <- c("F", "M", "F", "M", "F", "M")
truth    <- c("F", "M", "F", "M", "M", "M")
auto <- rnorm(6, 30, 2)
x <- auto * ifelse(truth == "F", 1, 0.5) * rnorm(6, 1, 0.04)
y <- auto * ifelse(truth == "F", 0, 0.5) * rnorm(6, 1, 0.05) + rnorm(6, 0.3, 0.1)
sex <- data.frame(sample = paste0("P", 1:6), declared, X_ratio = round(x / auto, 2),
                  Y_ratio = round(y / auto, 2))
sex$inferred <- ifelse(sex$X_ratio < 0.75 & sex$Y_ratio > 0.2, "M", "F")
sex$FLAG <- ifelse(sex$inferred != sex$declared, "<-- MISMATCH", "")
print(sex)

# With Bioconductor on real data (not run here):
# fq <- ShortRead::readFastq("R1.fastq.gz"); ShortRead::qa(...)
# Rsamtools::idxstatsBam("sample.bam")   # reads per chromosome -> chrX/chrY ratios

# YOUR TURN
# 1. Plot per-position quality: plot(per_pos, type = "l") before/after trimming.
# 2. Use the BAM from the Python exercise with Rsamtools::scanBam to get insert sizes.
