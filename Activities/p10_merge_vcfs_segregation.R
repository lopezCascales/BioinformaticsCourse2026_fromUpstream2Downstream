# Problem 10 — Merge single-sample VCFs + dominant segregation (base R). Run: Rscript p10_merge_vcfs_segregation.R
vcfs <- list(
  "II-1" = c("chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/1", "chr2\t500\t.\tC\tT\t.\tPASS\t.\tGT\t0/1", "chr3\t70\t.\tG\tA\t.\tPASS\t.\tGT\t1/1"),
  "II-2" = c("chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/1", "chr2\t500\t.\tC\tT\t.\tPASS\t.\tGT\t0/1", "chr5\t10\t.\tT\tC\t.\tPASS\t.\tGT\t0/1"),
  "I-1"  = c("chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/1", "chr5\t10\t.\tT\tC\t.\tPASS\t.\tGT\t0/1"),
  "I-2"  = c("chr3\t70\t.\tG\tA\t.\tPASS\t.\tGT\t0/1"),
  "II-3" = c("chr2\t500\t.\tC\tT\t.\tPASS\t.\tGT\t0/1", "chr3\t70\t.\tG\tA\t.\tPASS\t.\tGT\t0/1"))
affected <- c("II-1" = TRUE, "II-2" = TRUE, "I-1" = TRUE, "I-2" = FALSE, "II-3" = FALSE)
not_covered <- "II-3|chr1:100"

parse <- function(l) { f <- do.call(rbind, strsplit(l, "\t")); setNames(sub(":.*", "", f[, 10]), paste0(f[, 1], ":", f[, 2], ":", f[, 4], ">", f[, 5])) }
calls <- lapply(vcfs, parse)
sites <- unique(unlist(lapply(calls, names)))
sites <- sites[order(as.integer(sub("chr([0-9]+):.*", "\\1", sites)), as.integer(sub("^[^:]+:([0-9]+):.*", "\\1", sites)))]
M <- sapply(names(vcfs), function(s) {
  g <- calls[[s]][sites]
  pos <- sub("^([^:]+:[0-9]+):.*", "\\1", sites)
  ifelse(!is.na(g), g, ifelse(paste0(s, "|", pos) %in% not_covered, "./.", "0/0"))
})
rownames(M) <- sites; print(M)

carrier <- function(g) ifelse(startsWith(g, "."), NA, g != "0/0")
seg <- apply(M, 1, function(r) { c <- carrier(r); all(c[!is.na(c)] == affected[names(r)][!is.na(c)]) })
cat("Segregates (dominant):", sites[seg], "\n")
stopifnot(M["chr1:100:A>G", "II-3"] == "./.", M["chr5:10:T>C", "II-1"] == "0/0", identical(sites[seg], "chr1:100:A>G"))
cat("all tests passed\n")
