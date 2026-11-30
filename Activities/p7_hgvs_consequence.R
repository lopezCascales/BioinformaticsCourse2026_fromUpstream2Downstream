# Problem 7 — Genomic -> HGVS c. -> consequence (base R). Run: Rscript p7_hgvs_consequence.R
set.seed(7)
b <- c("T", "C", "A", "G")
codons <- apply(expand.grid(b, b, b, stringsAsFactors = FALSE)[, 3:1], 1, paste, collapse = "")
CODON <- setNames(strsplit("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", "")[[1]], codons)
THREE <- c(A="Ala",R="Arg",N="Asn",D="Asp",C="Cys",Q="Gln",E="Glu",G="Gly",H="His",I="Ile",L="Leu",
           K="Lys",M="Met",F="Phe",P="Pro",S="Ser",T="Thr",W="Trp",Y="Tyr",V="Val","*"="Ter")
comp <- function(s) chartr("ACGT", "TGCA", s)
revcomp <- function(s) paste(rev(strsplit(comp(s), "")[[1]]), collapse = "")
rand <- function(n) paste(sample(c("A", "C", "G", "T"), n, TRUE), collapse = "")

make_gene <- function(strand) {
  sense <- names(CODON)[CODON != "*"]
  cds <- paste0("ATG", paste(sample(sense, 38, TRUE), collapse = ""), "TAA")
  ex <- c(paste0(rand(20), substr(cds, 1, 40)), substr(cds, 41, 90), paste0(substr(cds, 91, 120), rand(25)))
  intr <- c(paste0("GT", rand(56), "AG"), paste0("GT", rand(76), "AG"))
  tx <- paste0(ex[1], intr[1], ex[2], intr[2], ex[3]); L <- nchar(tx); fl <- 100
  genome <- strsplit(paste0(rand(fl), if (strand == "+") tx else revcomp(tx), rand(fl)), "")[[1]]
  starts_tx <- c(0, nchar(ex[1]) + 60, nchar(ex[1]) + 60 + 50 + 80)
  ends_tx <- starts_tx + nchar(ex) - 1
  if (strand == "+") {
    exons <- cbind(fl + 1 + starts_tx, fl + 1 + ends_tx); lo <- exons[1, 1] + 20; hi <- exons[3, 1] + 29
  } else {
    exons <- cbind(fl + L - ends_tx, fl + L - starts_tx)[3:1, ]; hi <- exons[3, 2] - 20; lo <- exons[1, 2] - 29
  }
  list(genome = genome, exons = exons, lo = lo, hi = hi, cds = cds, strand = strand)
}

tx_pos <- function(G) {
  ord <- if (G$strand == "+") G$exons else G$exons[3:1, ]
  unlist(lapply(seq_len(nrow(ord)), function(k)
    if (G$strand == "+") ord[k, 1]:ord[k, 2] else ord[k, 2]:ord[k, 1]))
}

c_exonic <- function(i, i1, i2) {
  v <- i - i1 + 1
  if (v < 1) paste0("c.", v - 1) else if (i > i2) paste0("c.*", i - i2) else paste0("c.", v)
}

c_notation <- function(g, G) {
  pos <- tx_pos(G)
  i1 <- match(if (G$strand == "+") G$lo else G$hi, pos); i2 <- match(if (G$strand == "+") G$hi else G$lo, pos)
  if (g %in% pos) return(list(c = c_exonic(match(g, pos), i1, i2), splice = NA))
  ord <- if (G$strand == "+") G$exons else G$exons[3:1, ]
  for (k in 1:(nrow(ord) - 1)) {
    if (G$strand == "+") { ep <- ord[k, 2]; sn <- ord[k + 1, 1]; inside <- ep < g && g < sn; d1 <- g - ep; d2 <- sn - g }
    else { ep <- ord[k, 1]; sn <- ord[k + 1, 2]; inside <- sn < g && g < ep; d1 <- ep - g; d2 <- g - sn }
    if (inside) {
      if (d1 <= d2) return(list(c = paste0(c_exonic(match(ep, pos), i1, i2), "+", d1), splice = if (d1 <= 2) "donor" else NA))
      return(list(c = paste0(c_exonic(match(sn, pos), i1, i2), "-", d2), splice = if (d2 <= 2) "acceptor" else NA))
    }
  }
  stop("outside transcript")
}

consequence <- function(g, ref, alt, G) {
  if (G$genome[g] != ref) stop("REF mismatch at ", g)
  cn <- c_notation(g, G); tr <- if (G$strand == "+") ref else comp(ref); ta <- if (G$strand == "+") alt else comp(alt)
  hc <- paste0(cn$c, tr, ">", ta)
  if (!is.na(cn$splice)) return(c(hc, paste0("splice_", cn$splice, "_variant"), "p.?"))
  if (grepl("[+-]", substring(cn$c, 3))) return(c(hc, "intron_variant", "p.(=)"))
  if (grepl("^c\\.[-*]", cn$c)) return(c(hc, "UTR_variant", "p.(=)"))
  n <- as.integer(substring(cn$c, 3)); k <- (n - 1) %/% 3; off <- (n - 1) %% 3
  codon <- substr(G$cds, 3 * k + 1, 3 * k + 3); mut <- codon; substr(mut, off + 1, off + 1) <- ta
  ar <- CODON[[codon]]; aa <- CODON[[mut]]; p <- paste0("p.(", THREE[[ar]], k + 1)
  if (k == 0 && ar == "M" && aa != "M") return(c(hc, "start_lost", "p.(Met1?)"))
  if (ar == aa) return(c(hc, "synonymous_variant", paste0(p, "=)")))
  if (aa == "*") return(c(hc, "stop_gained", paste0(p, "Ter)")))
  if (ar == "*") return(c(hc, "stop_lost", paste0(p, THREE[[aa]], "ext*?)")))
  c(hc, "missense_variant", paste0(p, THREE[[aa]], ")"))
}

for (strand in c("+", "-")) {
  G <- make_gene(strand); st <- if (strand == "+") 1 else -1
  first <- if (strand == "+") G$lo else G$hi; last <- if (strand == "+") G$hi else G$lo
  stopifnot(c_notation(first, G)$c == "c.1", G$genome[first] == if (strand == "+") "A" else "T",
            c_notation(first - st, G)$c == "c.-1", c_notation(last, G)$c == "c.120",
            c_notation(last + st, G)$c == "c.*1")
  e1 <- if (strand == "+") G$exons[1, 2] else G$exons[3, 1]
  stopifnot(c_notation(e1, G)$c == "c.40", c_notation(e1 + st, G)$c == "c.40+1",
            c_notation(e1 + st, G)$splice == "donor")
  stopifnot(consequence(first, G$genome[first], if (strand == "+") "G" else "C", G)[2] == "start_lost")
  stopifnot(inherits(try(consequence(first, "N", "A", G), silent = TRUE), "try-error"))
  print(consequence(first + 9 * st, G$genome[first + 9 * st], setdiff(c("A", "C"), G$genome[first + 9 * st])[1], G))
}
cat("all tests passed\n")
