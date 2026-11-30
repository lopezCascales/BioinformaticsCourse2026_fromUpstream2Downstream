# Problem 6 — Depth with a difference array (base R). Run: Rscript p6_coverage_sweep.R
depth_diff <- function(starts, ends, L) {     # 0-based half-open input
  diff <- tabulate(starts + 1, nbins = L + 1) - tabulate(ends + 1, nbins = L + 1)
  cumsum(diff)[1:L]
}
depth_naive <- function(starts, ends, L) {
  d <- integer(L)
  for (k in seq_along(starts)) { i <- (starts[k] + 1):ends[k]; d[i] <- d[i] + 1L }
  d
}
longest_zero_run <- function(d) {
  r <- rle(d == 0); ends <- cumsum(r$lengths); starts <- ends - r$lengths
  z <- which(r$values)
  if (!length(z)) return(c(length = 0))
  k <- z[which.max(r$lengths[z])]
  c(length = r$lengths[k], start0 = starts[k], end0 = ends[k])
}

s <- c(0, 2, 2, 7); e <- c(3, 5, 3, 8)
stopifnot(identical(as.integer(depth_diff(s, e, 10)), c(1L, 1L, 3L, 1L, 1L, 0L, 0L, 1L, 0L, 0L)),
          identical(as.integer(depth_diff(s, e, 10)), depth_naive(s, e, 10)))
stopifnot(isTRUE(all.equal(unname(longest_zero_run(c(1, 0, 0, 1, 0))), c(2, 1, 3))))

set.seed(26); L <- 1e6
st <- sample.int(L - 150, 2e5) - 1; st <- st[st < 4e5 | st > 402000]
print(system.time(d <- depth_diff(st, st + 150, L)))
cat(sprintf("mean depth %.1fx, %% >= 10x %.1f%%\n", mean(d), 100 * mean(d >= 10)))
print(longest_zero_run(d))
cat("all tests passed\n")
