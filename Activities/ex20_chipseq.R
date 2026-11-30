# Chapter 20 — TF ChIP-seq in base R (no BAM needed): strand cross-correlation, NSC/RSC,
# Poisson peak calling with vs without input (amplified region), FRiP, motif enrichment, TSS distance.
# Run: Rscript ex20_chipseq.R
set.seed(20)
L <- 2e6; RL <- 50; FRAG <- 200; MOTIF <- "TGACTCA"
genome <- sample(c("A", "C", "G", "T"), L, replace = TRUE)
sites <- sort(sample(5000:(L - 5000), 400))
for (c in sites) genome[(c - 3):(c + 3)] <- strsplit(MOTIF, "")[[1]]
tss <- sort(c(sites[1:150] + sample(-800:800, 150, replace = TRUE), sample(5000:(L - 5000), 300)))
amp <- c(1e6, 1.1e6)

simulate <- function(n_bg, with_sites) {
  s <- sample.int(L - FRAG, n_bg)
  s <- c(s, rep(s[s >= amp[1] & s < amp[2]], 2))               # 3x copies in the amplified region
  if (with_sites) s <- c(s, unlist(lapply(sites, function(c)
    round(c - FRAG / 2 + rnorm(rpois(1, runif(1, 20, 80)), 0, 25)))))
  plus <- runif(length(s)) < 0.5
  data.frame(start = ifelse(plus, s, s + FRAG - RL), strand = ifelse(plus, "+", "-"))
}
chip <- simulate(150000, TRUE); inp <- simulate(150000, FALSE)
cat(sprintf("ChIP %d reads, input %d reads, %d sites\n", nrow(chip), nrow(inp), length(sites)))

# 1. Cross-correlation of + read 5' ends with - read 5' ends
plus <- tabulate(chip$start[chip$strand == "+"] + 1, L + RL)
minus <- tabulate(chip$start[chip$strand == "-"] + RL + 1, L + RL)
shifts <- seq(0, 400, 5)
cc <- sapply(shifts, function(d) cor(plus[1:(L - d)], minus[(1 + d):L]))
frag_est <- shifts[which.max(cc[-(1:10)]) + 10]
nsc <- max(cc) / min(cc); rsc <- (max(cc) - min(cc)) / (cc[shifts == RL] - min(cc))
cat(sprintf("\n1. Fragment length %d bp (true %d); NSC %.2f, RSC %.2f (ENCODE: >1.05, >0.8)\n", frag_est, FRAG, nsc, rsc))
cat("   (simulated genome = perfect mappability -> no phantom peak at the read length, so RSC is inflated)\n")

# 2. Shift reads to fragment centres, 100 bp bins, Poisson with local lambda
B <- 100; nb <- L / B + 1
centre <- function(d) ifelse(d$strand == "+", d$start + frag_est / 2, d$start + RL - frag_est / 2)
cnt <- function(x) tabulate(floor(x / B) + 1, nb)
cc_chip <- cnt(centre(chip)); cc_inp <- cnt(centre(inp)) * nrow(chip) / nrow(inp)
smooth <- function(x, w) as.numeric(stats::filter(x, rep(1 / w, w), sides = 2)) |> (\(v) ifelse(is.na(v), mean(x), v))()

call_peaks <- function(use_input) {
  lam <- rep(mean(cc_chip), nb)
  lam <- if (use_input) pmax(lam, smooth(cc_inp, 10), smooth(cc_inp, 50), smooth(cc_inp, 100))
         else pmax(lam, smooth(cc_chip, 50), smooth(cc_chip, 100))
  win <- round(smooth(cc_chip, 2) * 2)
  q <- p.adjust(ppois(win - 1, lam * 2, lower.tail = FALSE), "BH")
  sig <- which(q < 0.01)
  if (!length(sig)) return(data.frame(start = numeric(), end = numeric()))
  grp <- cumsum(c(1, diff(sig) > 1))
  data.frame(start = (tapply(sig, grp, min) - 1) * B, end = tapply(sig, grp, max) * B)
}
cat("\n2. Peaks (q < 0.01)\n")
for (ui in c(FALSE, TRUE)) {
  P <- call_peaks(ui)
  rec <- mean(sapply(sites, function(c) any(P$start <= c & P$end >= c)))
  no_site <- sum(!mapply(function(s, e) any(sites >= s & sites <= e), P$start, P$end))
  in_amp <- sum(P$start < amp[2] & P$end > amp[1])
  cat(sprintf("   %s: %d peaks, recovered %.0f%%, without true site %d, in amplified region %d (true sites %d)\n",
              if (ui) "with input" else "no input  ", nrow(P), 100 * rec, no_site, in_amp,
              sum(sites >= amp[1] & sites < amp[2])))
}
P <- call_peaks(TRUE)
x <- centre(chip); idx <- findInterval(x, P$start)
frip <- mean(idx > 0 & x < P$end[pmax(idx, 1)])
cat(sprintf("   FRiP %.3f (ENCODE TF: >= 0.01)\n", frip))

# 3. Motif within +/-50 bp of peak centre vs random positions
rc <- paste(rev(strsplit(chartr("ACGT", "TGCA", MOTIF), "")[[1]]), collapse = "")
has_motif <- function(c) { s <- paste(genome[max(1, c - 50):min(L, c + 50)], collapse = "")
                           grepl(MOTIF, s, fixed = TRUE) || grepl(rc, s, fixed = TRUE) }
mid <- round((P$start + P$end) / 2)
summit <- mapply(function(s, e) { b <- (s / B + 1):(e / B); (b[which.max(cc_chip[b])] - 1) * B + B / 2 }, P$start, P$end)
bg <- mean(sapply(sample(100:(L - 100), 3000), has_motif))
for (nm in c("peak centre", "summit")) {
  pos <- if (nm == "summit") summit else mid; fg <- mean(sapply(pos, has_motif))
  cat(sprintf("\n3. Motif within 50 bp of %s: %.0f%% vs background %.1f%% (binom p = %.1e)", nm, 100 * fg, 100 * bg,
              binom.test(round(fg * length(pos)), length(pos), bg, alternative = "greater")$p.value))
}
cat("\n   -> use SUMMITS (+/-50-100 bp) for motif analysis, not the middle of a merged/wide peak\n")

# 4. Distance to nearest TSS
d <- sapply(summit, function(m) min(abs(tss - m)))
cat(sprintf("4. Peaks within 1 kb of a TSS: %.0f%%  (ChIPseeker::annotatePeak in practice)\n", 100 * mean(d <= 1000)))

# YOUR TURN: change FRAG to 300 and check the cross-correlation estimate; remove the input from the amplified
# region (simulate a different cell line as control) and watch the false peaks come back.
