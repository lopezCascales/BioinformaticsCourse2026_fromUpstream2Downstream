#!/usr/bin/env Rscript
# panel_coverage.R — R version of panel_coverage.py, with built-in tests.
# Run:   Rscript panel_coverage.R data/S3.depth.tsv data/panel.bed results/S3_R 20 10
# Tests: Rscript panel_coverage.R --test
# Real projects: use optparse/argparse for CLI parsing and testthat for tests; renv for versions.

low_runs <- function(pos, depth, min_depth) {
  low <- depth < min_depth
  if (!any(low)) return(data.frame(start = integer(), end = integer()))
  brk <- c(TRUE, diff(pos) != 1 | diff(low) != 0)        # new run when position jumps or state flips
  run <- cumsum(brk)
  runs <- split(seq_along(pos), run)
  runs <- runs[vapply(runs, function(i) low[i[1]], logical(1))]
  data.frame(start = vapply(runs, function(i) pos[i[1]] - 1L, numeric(1)),   # BED 0-based
             end   = vapply(runs, function(i) pos[tail(i, 1)], numeric(1)), row.names = NULL)
}

merge_gaps <- function(g, d) {
  if (nrow(g) < 2) return(g)
  g <- g[order(g$chrom, g$name, g$start), ]
  out <- g[1, ]
  for (k in 2:nrow(g)) {
    last <- nrow(out)
    if (g$chrom[k] == out$chrom[last] && g$name[k] == out$name[last] && g$start[k] - out$end[last] <= d)
      out$end[last] <- max(out$end[last], g$end[k]) else out <- rbind(out, g[k, ])
  }
  out
}

run_tests <- function() {
  r <- low_runs(1:5, c(30, 5, 5, 30, 2), 20)
  stopifnot(identical(r$start, c(1, 4)), identical(r$end, c(3, 5)))
  stopifnot(nrow(low_runs(1:2, c(50, 50), 20)) == 0)
  r <- low_runs(c(1, 2, 10), c(0, 0, 0), 20)
  stopifnot(identical(r$start, c(0, 9)), identical(r$end, c(2, 10)))
  stopifnot(identical(low_runs(1:2, c(20, 19), 20)$start, 1))          # 20x passes
  g <- data.frame(chrom = "chr1", start = c(0, 5, 20), end = c(3, 8, 22), name = "T")
  stopifnot(nrow(merge_gaps(g, 2)) == 2, merge_gaps(g, 2)$end[1] == 8)
  cat("all R tests passed\n")
}

main <- function(args) {
  if (length(args) >= 1 && args[1] == "--test") return(run_tests())
  if (length(args) < 3) stop("usage: panel_coverage.R depth.tsv targets.bed out_prefix [min_depth] [merge]")
  min_depth <- if (length(args) >= 4) as.integer(args[4]) else 20L
  merge_d <- if (length(args) >= 5) as.integer(args[5]) else 0L
  for (f in args[1:2]) if (!file.exists(f)) { message("ERROR missing input: ", f); quit(status = 2) }
  dep <- read.delim(args[1], header = FALSE, col.names = c("chrom", "pos", "depth"))
  bed <- read.delim(args[2], header = FALSE, col.names = c("chrom", "start", "end", "name"))
  stats <- list(); gaps <- list()
  for (i in seq_len(nrow(bed))) {
    t <- bed[i, ]; pos <- (t$start + 1):t$end
    sub <- dep[dep$chrom == t$chrom & dep$pos %in% pos, ]
    d <- sub$depth[match(pos, sub$pos)]; d[is.na(d)] <- 0          # missing = 0x
    stats[[i]] <- data.frame(t, mean_depth = round(mean(d), 1),
                             pct_ge = round(100 * mean(d >= min_depth), 1))
    g <- low_runs(pos, d, min_depth)
    if (nrow(g)) gaps[[i]] <- data.frame(chrom = t$chrom, g, name = t$name)
  }
  stats <- do.call(rbind, stats); names(stats)[6] <- paste0("pct_ge_", min_depth, "x")
  gaps <- merge_gaps(do.call(rbind, gaps), merge_d)
  dir.create(dirname(args[3]), showWarnings = FALSE, recursive = TRUE)
  write.table(stats, paste0(args[3], ".targets.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(gaps, paste0(args[3], ".gaps.bed"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  print(stats); cat(nrow(gaps), "gap intervals\n")
}

main(commandArgs(trailingOnly = TRUE))
