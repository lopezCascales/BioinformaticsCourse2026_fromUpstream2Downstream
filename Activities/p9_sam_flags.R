# Problem 9 — SAM FLAG decoding and per-exon counts (base R). Run: Rscript p9_sam_flags.R
FLAGS <- c(paired = 1, proper_pair = 2, unmapped = 4, mate_unmapped = 8, reverse = 16, mate_reverse = 32,
           read1 = 64, read2 = 128, secondary = 256, qc_fail = 512, duplicate = 1024, supplementary = 2048)
EXCLUDE <- 4 + 256 + 512 + 1024 + 2048
decode <- function(flag) names(FLAGS)[bitwAnd(flag, FLAGS) > 0]

sam <- c("@HD\tVN:1.6", "@SQ\tSN:chr1\tLN:10000",
  "r1\t99\tchr1\t100\t60\t50M\t=\t300\t250\tA\t*", "r2\t147\tchr1\t300\t60\t50M\t=\t100\t-250\tA\t*",
  "r3\t1123\tchr1\t120\t60\t50M\t=\t320\t250\tA\t*", "r4\t355\tchr1\t130\t0\t50M\t=\t330\t250\tA\t*",
  "r5\t2145\tchr1\t140\t60\t20S30M\t=\t330\t250\tA\t*", "r6\t99\tchr1\t180\t10\t50M\t=\t400\t270\tA\t*",
  "r7\t4\t*\t0\t0\t*\t*\t0\t0\tA\t*", "r8\t99\tchr1\t480\t60\t10M500N40M\t=\t1200\t770\tA\t*",
  "r9\t611\tchr1\t150\t60\t50M\t=\t350\t250\tA\t*")
exons <- data.frame(chrom = "chr1", start = c(100, 300, 1000), end = c(199, 399, 1099), name = c("ex1", "ex2", "ex3"))

blocks <- function(pos, cigar) {
  n <- as.integer(regmatches(cigar, gregexpr("[0-9]+", cigar))[[1]])
  op <- regmatches(cigar, gregexpr("[MIDNSHP=X]", cigar))[[1]]
  out <- NULL; cur <- pos
  for (k in seq_along(op)) {
    if (op[k] %in% c("M", "=", "X", "D")) { out <- rbind(out, c(cur, cur + n[k] - 1)); cur <- cur + n[k] }
    else if (op[k] == "N") cur <- cur + n[k]
  }
  out
}

x <- read.delim(text = sam[!startsWith(sam, "@")], header = FALSE, colClasses = "character")[, 1:6]
names(x) <- c("qname", "flag", "chrom", "pos", "mapq", "cigar")
x$flag <- as.integer(x$flag); x$pos <- as.integer(x$pos); x$mapq <- as.integer(x$mapq)
keep <- bitwAnd(x$flag, EXCLUDE) == 0 & x$mapq >= 20
counts <- setNames(integer(nrow(exons)), exons$name)
for (i in which(keep)) {
  bl <- blocks(x$pos[i], x$cigar[i])
  for (j in seq_len(nrow(exons))) if (any(bl[, 1] <= exons$end[j] & exons$start[j] <= bl[, 2])) counts[j] <- counts[j] + 1
}
print(counts); cat("excluded:", x$qname[!keep], "\n")
stopifnot(identical(decode(99), c("paired", "proper_pair", "mate_reverse", "read1")),
          all(counts == 1), setequal(x$qname[!keep], c("r3", "r4", "r5", "r6", "r7", "r9")))
cat("all tests passed\n")
