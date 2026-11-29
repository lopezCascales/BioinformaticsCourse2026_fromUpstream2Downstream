# Exercise 2 — Validate a FASTQ file and compute mean quality (base R)
# Run: Rscript ex2_fastq_qc.R data/reads.fastq

args <- commandArgs(trailingOnly = TRUE)
path <- if (length(args)) args[1] else "data/reads.fastq"
lines <- readLines(path, warn = FALSE)

phred33 <- function(q) utf8ToInt(q) - 33L

starts <- seq(1, length(lines), by = 4)
for (k in seq_along(starts)) {
  rec <- lines[starts[k]:min(starts[k] + 3, length(lines))]
  if (length(rec) < 4) {
    message("record ", k, ": ERROR truncated (", length(rec), " of 4 lines)"); next
  }
  if (!startsWith(rec[1], "@") || !startsWith(rec[3], "+")) {
    message("record ", k, ": ERROR header/separator"); next
  }
  if (nchar(rec[2]) != nchar(rec[4])) {
    message("record ", k, ": ERROR seq length != qual length"); next
  }
  q <- phred33(rec[4])
  cat(sprintf("%s\tlen=%d\tmeanQ=%.1f\tminQ=%d\n",
              substring(rec[1], 2), nchar(rec[2]), mean(q), min(q)))
}

# With Bioconductor: ShortRead::readFastq() and ShortRead::qa()
# YOUR TURN: turn the loop into a check_record() function and apply it with purrr::map().
