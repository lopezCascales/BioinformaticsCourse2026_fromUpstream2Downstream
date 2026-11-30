# Chapter 08 — Same library, different sequencers (base R): poly-G, GC bias, concordance, cross-platform batch
# Run: Rscript ex08_sequencers.R
set.seed(8)
# 1. poly-G
read2c <- function(ins, rl = 150) { f <- paste(sample(c("A", "C", "G", "T"), ins, TRUE), collapse = "")
  if (ins >= rl) return(substr(f, 1, rl)); s <- substr(paste0(f, "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"), 1, rl)
  paste0(s, strrep("G", rl - nchar(s))) }
reads <- vapply(pmax(30, round(rnorm(3000, 250, 90))), read2c, "")
trim <- function(s) sub("G{10,}$", "", s)
cat(sprintf("1. poly-G tails: %.1f%% -> after trimming %.1f%%\n", 100 * mean(grepl("G{10}$", reads)),
            100 * mean(grepl("G{10}$", vapply(reads, trim, "")))))
# 2. GC bias
gc <- runif(20000, 0.2, 0.8); bins <- cut(gc, seq(0.2, 0.8, 0.1))
covB <- rpois(20000, 30 * exp(-((gc - 0.48)^2) / 0.02))
cat("2. Platform B relative coverage by GC bin:\n"); print(round(tapply(covB, bins, mean) / median(covB), 2))
# 3. Concordance by context
n <- 20000; type <- sample(c("SNV", "indel_nonHP", "indel_HP"), n, TRUE, c(0.85, 0.1, 0.05))
sens <- list(A = c(SNV = 0.995, indel_nonHP = 0.97, indel_HP = 0.93), C = c(SNV = 0.993, indel_nonHP = 0.95, indel_HP = 0.75))
called <- lapply(sens, function(s) runif(n) < s[type])
for (t in unique(type)) { a <- called$A & type == t; c2 <- called$C & type == t
  cat(sprintf("3. %-12s Jaccard(A, C) on true variants = %.3f\n", t, sum(a & c2) / sum(a | c2))) }
# 4. Cross-platform RNA-seq
G <- 2000; cond <- rep(0:1, each = 4); base <- rnorm(G, 6, 2); de <- c(rep(1.2, 150), rep(0, G - 150))
shift <- rnorm(G, 0, 0.4); mk <- function(s) base + outer(de, cond) + s + matrix(rnorm(G * 8, 0, 0.4), G)
X <- cbind(mk(0), mk(shift)); plat <- rep(0:1, each = 8)
pc1 <- prcomp(t(X))$x[, 1]
cat(sprintf("4. |cor(PC1, platform)| = %.2f, |cor(PC1, condition)| = %.2f\n", abs(cor(pc1, plat)), abs(cor(pc1, rep(cond, 2)))))
p <- apply(X, 1, function(y) summary(lm(y ~ factor(plat) + factor(rep(cond, 2))))$coefficients[3, 4])
s <- which(p.adjust(p, "BH") < 0.05)
cat(sprintf("   ~ platform + condition: %d significant, %d true, %d false\n", length(s), sum(s <= 150), sum(s > 150)))
