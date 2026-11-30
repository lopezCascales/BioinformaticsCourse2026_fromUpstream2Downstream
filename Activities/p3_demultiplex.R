# Problem 3 — Demultiplex with 1 mismatch (base R). Run: Rscript p3_demultiplex.R
hamming <- function(a, b) {
  stopifnot(nchar(a) == nchar(b))
  sum(strsplit(a, "")[[1]] != strsplit(b, "")[[1]])
}

validate <- function(sheet) {
  p <- paste("duplicated index", unique(sheet[duplicated(sheet)]))
  if (!length(sheet[duplicated(sheet)])) p <- character()
  pairs <- combn(names(sheet), 2)
  for (k in seq_len(ncol(pairs))) {
    a <- sheet[[pairs[1, k]]]; b <- sheet[[pairs[2, k]]]
    if (a != b && hamming(a, b) <= 2)
      p <- c(p, sprintf("%s/%s indexes too similar (distance %d)", pairs[1, k], pairs[2, k], hamming(a, b)))
  }
  p
}

neighbours <- function(idx) {
  ch <- strsplit(idx, "")[[1]]
  out <- idx
  for (k in seq_along(ch)) for (b in setdiff(c("A", "C", "G", "T", "N"), ch[k])) {
    x <- ch; x[k] <- b; out <- c(out, paste(x, collapse = ""))
  }
  out
}

build_lookup <- function(sheet) {
  keys <- character(); vals <- character()
  for (s in names(sheet)) { nb <- neighbours(sheet[[s]]); keys <- c(keys, nb); vals <- c(vals, rep(s, length(nb))) }
  amb <- unique(keys[duplicated(keys)])
  amb <- amb[vapply(amb, function(k) length(unique(vals[keys == k])) > 1, logical(1))]
  keep <- !keys %in% amb & !duplicated(keys)
  setNames(vals[keep], keys[keep])               # named vector = hash lookup
}

demultiplex <- function(reads, sheet) {
  lk <- build_lookup(sheet)
  s <- unname(lk[reads]); s[is.na(s)] <- "undetermined"
  table(s)
}

sheet <- c(P001 = "ACGTACGT", P002 = "TGCATGCA", P003 = "GGGGCCCC", P004 = "ACGTACGA")
print(validate(sheet))
good <- sheet[names(sheet) != "P004"]
reads <- c(rep("ACGTACGT", 5), rep("ACGTACGG", 2), rep("TGCATGCA", 3), "TGCATGCN", rep("AAAAAAAA", 2))
c1 <- demultiplex(reads, good); print(c1)
stopifnot(c1[["P001"]] == 7, c1[["P002"]] == 4, c1[["undetermined"]] == 2)
stopifnot(demultiplex("ACGTACGG", sheet)[["undetermined"]] == 1)
stopifnot(identical(validate(c(a = "AAAA", b = "AAAA")), "duplicated index AAAA"))
cat("all tests passed\n")
