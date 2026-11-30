# Problem 2 — PASS variants per panel gene (base R). Run: Rscript p2_variants_per_gene.R
# (run p2_variants_per_gene.py first, or the files below are written here)
dir.create("data", showWarnings = FALSE)
writeLines(c("chr7\t100\t200\tCFTR", "chr7\t300\t400\tCFTR", "chr13\t1000\t1100\tBRCA2", "chr17\t50\t60\tBRCA1"),
           "data/panel.bed")
writeLines(c("##fileformat=VCFv4.2", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
             "7\t101\t.\tA\tG\t50\tPASS\t.", "chr7\t200\t.\tC\tT\t50\tPASS\t.",
             "chr7\t201\t.\tC\tT\t50\tPASS\t.", "chr7\t350\t.\tG\tA,C\t50\tPASS\t.",
             "chr13\t1050\t.\tT\tC\t10\tLowQual\t.", "chr17\t55\t.\tG\tT\t50\tPASS\t."), "data/calls.vcf")

norm_chrom <- function(x) ifelse(startsWith(x, "chr"), x, paste0("chr", x))

count_variants <- function(vcf, bed) {
  b <- read.delim(bed, header = FALSE, col.names = c("chrom", "start", "end", "gene"))
  b$chrom <- norm_chrom(b$chrom)
  body <- grep("^#", readLines(vcf), value = TRUE, invert = TRUE)
  per_gene <- setNames(integer(length(unique(b$gene))), unique(b$gene))
  if (!length(body)) return(list(per_gene = per_gene, outside = character(), skipped = 0))
  v <- read.delim(text = body, header = FALSE, colClasses = "character")[, c(1, 2, 7)]
  names(v) <- c("chrom", "pos", "filter"); v$chrom <- norm_chrom(v$chrom); v$pos <- as.integer(v$pos)
  skipped <- sum(!v$filter %in% c("PASS", ".")); v <- v[v$filter %in% c("PASS", "."), ]
  gene <- vapply(seq_len(nrow(v)), function(i) {
    hit <- b$gene[b$chrom == v$chrom[i] & b$start <= v$pos[i] - 1 & v$pos[i] - 1 < b$end]  # 1->0-based
    if (length(hit)) hit[1] else NA_character_
  }, character(1))
  tab <- table(factor(gene[!is.na(gene)], levels = names(per_gene)))
  list(per_gene = c(tab), outside = paste0(v$chrom, ":", v$pos)[is.na(gene)], skipped = skipped)
}

r <- count_variants("data/calls.vcf", "data/panel.bed")
print(r)
stopifnot(identical(unname(r$per_gene), c(3L, 0L, 1L)), r$outside == "chr7:201", r$skipped == 1)
writeLines(c("##fileformat=VCFv4.2", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"), "data/empty.vcf")
stopifnot(all(count_variants("data/empty.vcf", "data/panel.bed")$per_gene == 0))
cat("all tests passed\n")
