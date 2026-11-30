# Chapter 15 — Droplet preprocessing ideas in base R: barcode correction, UMI collapse, knee, saturation, doublets
# Run: Rscript ex15_droplets.R     (smaller simulation than the Python version)
# Real tools: Cell Ranger, STARsolo, alevin-fry; DropletUtils::emptyDrops / barcodeRanks (Bioconductor)
set.seed(15)
rand_seq <- function(n, k) vapply(seq_len(n), function(i) paste(sample(c("A", "C", "G", "T"), k, TRUE), collapse = ""), "")
whitelist <- unique(rand_seq(6000, 16)); cells <- whitelist[1:150]; empties <- whitelist[151:2150]
mk <- function(bcs, nmol) {
  out <- lapply(bcs, function(bc) { n <- nmol(); if (n == 0) return(NULL)
    u <- rand_seq(n, 12); g <- sample(200, n, TRUE); cp <- rpois(n, 3) + 1
    data.frame(bc = bc, umi = rep(u, cp), gene = rep(g, cp)) })
  do.call(rbind, out)
}
reads <- rbind(mk(cells, function() round(rlnorm(1, 6.5, 0.4))), mk(empties, function() rpois(1, 12)))
mut <- function(s, rate) { x <- strsplit(s, "")[[1]]; i <- runif(length(x)) < rate
  x[i] <- vapply(x[i], function(b) sample(setdiff(c("A", "C", "G", "T"), b), 1), ""); paste(x, collapse = "") }
reads$bc <- vapply(reads$bc, mut, "", rate = 0.005)
cat(format(nrow(reads), big.mark = ","), "reads\n")

# 1. Barcode correction via a hash of all 1-mismatch neighbours (named vector)
nb <- unlist(lapply(whitelist, function(bc) { x <- strsplit(bc, "")[[1]]
  unlist(lapply(1:16, function(i) vapply(setdiff(c("A", "C", "G", "T", "N"), x[i]), function(b) { y <- x; y[i] <- b; paste(y, collapse = "") }, ""))) }))
owner <- rep(whitelist, each = 16 * 4)
amb <- unique(nb[duplicated(nb)])
lookup <- setNames(owner, nb)[!nb %in% amb]
exact <- reads$bc %in% whitelist
corr <- !exact & reads$bc %in% names(lookup)
reads$bc[corr] <- lookup[reads$bc[corr]]
cat(sprintf("1. exact %.2f%%, corrected %.2f%%, invalid %.2f%%\n", 100 * mean(exact), 100 * mean(corr), 100 * mean(!exact & !corr)))
reads <- reads[exact | corr, ]

# 2-3. UMIs per barcode and knee
mol <- unique(reads[, c("bc", "umi", "gene")])
umis <- sort(table(mol$bc), decreasing = TRUE)
lr <- log10(seq_along(umis)); lu <- log10(as.numeric(umis))
slope <- diff(lu) / diff(lr); knee <- which.min(slope[5:500]) + 4
called <- names(umis)[1:knee]
cat(sprintf("2-3. molecules %d; knee at rank %d; true cells recovered %d / %d; empties called %d\n",
            nrow(mol), knee, sum(called %in% cells), length(cells), sum(!called %in% cells)))

# 4. Saturation and 5. doublets
inc <- reads$bc %in% called
cat(sprintf("4. sequencing saturation %.1f%%\n", 100 * (1 - nrow(unique(reads[inc, ])) / sum(inc))))
for (n in c(2000, 10000, 20000)) { lam <- n / 80000; p1 <- lam * exp(-lam); p2 <- 1 - exp(-lam) - p1
  cat(sprintf("5. load %5d cells -> multiplets %.1f%%\n", n, 100 * p2 / (p1 + p2))) }
stopifnot(sum(called %in% cells) >= 0.95 * length(cells))
