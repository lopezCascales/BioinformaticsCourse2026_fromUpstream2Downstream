# Problem 11 — FASTQ summary with N50 (base R). Run: Rscript p11_fastq_summary.R (after the .py writes data/)
n50 <- function(len) {
  if (!length(len)) return(0)
  s <- sort(len, decreasing = TRUE); s[which(cumsum(s) >= sum(s) / 2)[1]]
}

summarise <- function(path, chunk = 40000) {
  con <- gzfile(path, "r"); on.exit(close(con))
  lens <- integer(); qsum <- 0; q30 <- 0; gc <- 0
  repeat {                                              # stream in chunks of 10,000 records
    l <- readLines(con, n = chunk)
    if (!length(l)) break
    if (length(l) %% 4 != 0) stop(basename(path), ": truncated file (", length(l) %% 4, " extra lines)")
    s <- l[c(FALSE, TRUE, FALSE, FALSE)]; q <- l[c(FALSE, FALSE, FALSE, TRUE)]
    if (any(nchar(s) != nchar(q))) stop(basename(path), ": seq/qual length mismatch")
    lens <- c(lens, nchar(s))
    qv <- utf8ToInt(paste(q, collapse = "")) - 33
    qsum <- qsum + sum(qv); q30 <- q30 + sum(qv >= 30)
    gc <- gc + sum(nchar(gsub("[^GC]", "", s)))
  }
  b <- sum(lens)
  data.frame(file = basename(path), reads = length(lens), bases = b, mean_len = round(b / length(lens), 1),
             n50 = n50(lens), mean_q = round(qsum / b, 1), pct_q30 = round(100 * q30 / b, 1), gc = round(100 * gc / b, 1))
}

if (!dir.exists("data")) stop("run p11_fastq_summary.py first to create the FASTQ files")
for (f in list.files("data", pattern = "\\.fastq\\.gz$", full.names = TRUE)) {
  r <- tryCatch(summarise(f), error = function(e) { message("ERROR ", conditionMessage(e)); NULL })
  if (!is.null(r)) print(r, row.names = FALSE)
}
stopifnot(n50(2:10) == 8, n50(100) == 100, n50(integer()) == 0, n50(c(1, 1, 1, 1, 100)) == 100)
cat("all tests passed\n")
