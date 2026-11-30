# Problem 1 — Longest ORF in six frames (base R). Run: Rscript p1_orfs.R
bases <- c("T", "C", "A", "G")
codons <- apply(expand.grid(bases, bases, bases, stringsAsFactors = FALSE)[, 3:1], 1, paste, collapse = "")
AA <- strsplit("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", "")[[1]]
CODON <- setNames(AA, codons)

revcomp <- function(s) paste(rev(strsplit(chartr("ACGTN", "TGCAN", s), "")[[1]]), collapse = "")
translate <- function(s) {
  if (nchar(s) < 3) return("")
  cod <- substring(s, seq(1, nchar(s) - 2, 3), seq(3, nchar(s), 3))
  aa <- CODON[cod]; aa[is.na(aa)] <- "X"; paste(aa, collapse = "")
}

longest_orf <- function(seq) {
  seq <- toupper(seq); n <- nchar(seq); best <- NULL
  for (strand in c("+", "-")) {
    s <- if (strand == "+") seq else revcomp(seq)
    for (frame in 0:2) {
      if (n - frame < 3) next
      starts <- seq(frame + 1, n - 2, 3)
      cod <- substring(s, starts, starts + 2)
      open <- NA
      for (k in seq_along(cod)) {
        if (is.na(open) && cod[k] == "ATG") open <- starts[k]
        else if (!is.na(open) && !is.na(CODON[cod[k]]) && CODON[cod[k]] == "*") {
          a <- open; b <- starts[k] + 2; len <- b - a + 1
          fwd <- if (strand == "+") c(a, b) else c(n - b + 1, n - a + 1)
          if (is.null(best) || len > best$len)
            best <- list(len = len, strand = strand, frame = frame, start = fwd[1], end = fwd[2],
                         protein = translate(substr(s, a, b)))
          open <- NA
        }
      }
    }
  }
  best
}

stopifnot(revcomp("ATGC") == "GCAT", translate("ATGGCCTAA") == "MA*")
r <- longest_orf("CCATGAAATAGCC")
stopifnot(r$strand == "+", r$start == 3, r$end == 11, r$protein == "MK*")
stopifnot(longest_orf(paste0("AA", revcomp("ATGTTTGGGTGA"), "AA"))$strand == "-")
stopifnot(is.null(longest_orf("CCCCCC")), is.null(longest_orf("ATGAAA")))
str(longest_orf("TTATGCGTACGTAGCATGAAACCCGGGTTTTAGAATGCCCTGACATTTTCATGCTTTAA"))
cat("all tests passed\n")
