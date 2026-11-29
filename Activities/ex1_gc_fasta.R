# Exercise 1 — GC content per record (base R, no Biostrings)
# Run: Rscript ex1_gc_fasta.R data/broken.fasta

read_fasta <- function(path) {
  lines <- trimws(readLines(path, warn = FALSE))
  lines <- lines[nzchar(lines)]                       # drop blank lines
  is_header <- startsWith(lines, ">")
  if (length(lines) > 0 && !is_header[1])
    stop(path, ": sequence before the first '>' header")
  record <- cumsum(is_header)                         # record number per line
  ids <- sub("^>(\\S*).*", "\\1", lines[is_header])
  seqs <- vapply(seq_along(ids), function(k)
    toupper(paste(lines[record == k & !is_header], collapse = "")), character(1))
  setNames(seqs, ids)
}

gc_content <- function(seq) {
  b <- strsplit(seq, "")[[1]]
  acgt <- sum(b %in% c("A", "C", "G", "T"))
  if (acgt == 0) return(NA_real_)
  sum(b %in% c("G", "C")) / acgt
}

args <- commandArgs(trailingOnly = TRUE)
path <- if (length(args)) args[1] else "data/broken.fasta"

seqs <- tryCatch(read_fasta(path), error = function(e) {
  message("ERROR: ", conditionMessage(e)); quit(status = 1)
})
res <- data.frame(id = names(seqs), length = nchar(seqs),
                  gc = round(vapply(seqs, gc_content, numeric(1)), 3),
                  row.names = NULL)
print(res)

# With Bioconductor:
# s <- Biostrings::readDNAStringSet(path)
# Biostrings::letterFrequency(s, "GC", as.prob = TRUE)
# (note: as.prob divides by total length, Ns included)

# YOUR TURN
# 1. Rewrite the vapply with purrr::map_dbl().
# 2. Make empty records raise a warning as well as returning NA.
