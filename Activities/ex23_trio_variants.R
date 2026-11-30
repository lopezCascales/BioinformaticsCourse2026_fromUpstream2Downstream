# Chapter 23 — Trio VCF -> candidates -> simplified ACMG points (base R)
# Run: Rscript ex23_trio_variants.R      Input: data/trio.vcf (SYNTHETIC)
# Optional: VariantAnnotation (Bioconductor) for real VCFs: readVcf(), geno(), info().

lines <- readLines("data/trio.vcf")
hdr <- strsplit(sub("^#", "", grep("^#CHROM", lines, value = TRUE)), "\t")[[1]]
body <- read.delim(text = lines[!startsWith(lines, "#")], header = FALSE,
                   col.names = hdr, colClasses = "character")
samples <- c("PROBAND", "MOTHER", "FATHER")

info_get <- function(info, key) sub(paste0(".*(^|;)", key, "=([^;]*).*"), "\\2", info)

# 1. Split multi-allelic records: one row per ALT --------------------------------
rows <- list()
for (i in seq_len(nrow(body))) {
  alts <- strsplit(body$ALT[i], ",")[[1]]
  for (ai in seq_along(alts)) {
    r <- list(chrom = body$CHROM[i], pos = as.integer(body$POS[i]), ref = body$REF[i],
              alt = alts[ai], filter = body$FILTER[i])
    for (k in c("GENE", "CSQ", "HGVSc", "CLNSIG", "MOI")) r[[k]] <- info_get(body$INFO[i], k)
    for (k in c("AF_GNOMAD", "REVEL", "LOEUF")) r[[k]] <- as.numeric(info_get(body$INFO[i], k))
    for (s in samples) {
      f <- strsplit(body[[s]][i], ":")[[1]]               # GT:AD:DP:GQ
      gt <- as.integer(strsplit(f[1], "[/|]")[[1]])
      ad <- as.integer(strsplit(f[2], ",")[[1]])
      r[[paste0(s, "_dose")]]   <- sum(gt == ai)
      r[[paste0(s, "_ploidy")]] <- length(gt)
      r[[paste0(s, "_DP")]]     <- as.integer(f[3])
      r[[paste0(s, "_GQ")]]     <- as.integer(f[4])
      r[[paste0(s, "_AB")]]     <- if (sum(ad)) ad[ai + 1] / sum(ad) else 0
    }
    rows[[length(rows) + 1]] <- r
  }
}
v <- do.call(rbind, lapply(rows, as.data.frame))
cat(nrow(v), "allele records\n")

# 2. QC ---------------------------------------------------------------------------
het <- v$PROBAND_dose == 1 & v$PROBAND_ploidy == 2
v$qc_fail <- paste0(ifelse(v$filter != "PASS", "FILTER;", ""),
                    ifelse(v$PROBAND_DP < 10, "DP<10;", ""),
                    ifelse(v$PROBAND_GQ < 20, "GQ<20;", ""),
                    ifelse(het & (v$PROBAND_AB < 0.25 | v$PROBAND_AB > 0.75), "AB;", ""))
print(v[v$qc_fail != "", c("GENE", "HGVSc", "qc_fail")])
v <- v[v$qc_fail == "", ]

# 3. Frequency ----------------------------------------------------------------------
af <- pmax(v$AF_GNOMAD, 0)
max_af <- ifelse(v$MOI == "AR", 0.01, 0.001)
v <- v[af <= max_af, ]

# 4. Inheritance -----------------------------------------------------------------
callable <- function(r, p) r[[paste0(p, "_DP")]] >= 10 && r[[paste0(p, "_GQ")]] >= 20
v$inheritance <- vapply(seq_len(nrow(v)), function(i) {
  r <- v[i, ]
  if (r$chrom == "chrX" && r$PROBAND_ploidy == 1 && r$PROBAND_dose == 1)
    return(if (r$MOTHER_dose >= 1) "X-linked hemizygous (maternal)" else "X-linked (de novo?)")
  if (r$PROBAND_dose == 1 && r$MOTHER_dose == 0 && r$FATHER_dose == 0)
    return(if (callable(r, "MOTHER") && callable(r, "FATHER")) "de novo" else "de novo? (low cov parent)")
  if (r$PROBAND_dose == 2 && r$MOTHER_dose == 1 && r$FATHER_dose == 1) return("AR homozygous")
  if (r$PROBAND_dose == 1) return(if (r$MOTHER_dose > 0) "inherited (maternal)" else "inherited (paternal)")
  "other"
}, character(1))

for (g in unique(v$GENE[v$MOI == "AR" & v$PROBAND_dose == 1])) {
  idx <- which(v$GENE == g & v$PROBAND_dose == 1)
  if (length(idx) >= 2 && any(v$MOTHER_dose[idx] > 0) && any(v$FATHER_dose[idx] > 0))
    v$inheritance[idx] <- "AR compound het"
}
fits <- with(v, (MOI == "AD" & startsWith(inheritance, "de novo")) |
                (MOI == "AR" & inheritance %in% c("AR homozygous", "AR compound het")) |
                (MOI == "XL" & startsWith(inheritance, "X-linked")))
cand <- v[fits, ]

# 5. Simplified ACMG points -----------------------------------------------------------
LOF <- c("stop_gained", "frameshift_variant", "splice_donor_variant", "splice_acceptor_variant")
acmg <- function(r) {
  ev <- c()
  if (r$CSQ %in% LOF && (r$MOI == "AR" || r$LOEUF < 0.6)) ev <- c(ev, PVS1 = 8)
  if (r$AF_GNOMAD < ifelse(r$MOI == "AR", 0.001, 0.0001)) ev <- c(ev, PM2_Supporting = 1)
  if (r$inheritance == "de novo") ev <- c(ev, PS2_Moderate = 2)
  if (r$inheritance == "AR compound het") ev <- c(ev, PM3 = 2)
  if (r$inheritance == "AR homozygous") ev <- c(ev, PM3_Supporting = 1)
  if (r$REVEL >= 0.7) ev <- c(ev, PP3 = 1)
  if (r$REVEL >= 0 && r$REVEL < 0.29) ev <- c(ev, BP4 = -1)
  pts <- sum(ev)
  cls <- if (pts >= 10) "Pathogenic" else if (pts >= 6) "Likely pathogenic" else
         if (pts >= 0) "VUS" else if (pts >= -6) "Likely benign" else "Benign"
  c(evidence = paste(names(ev), collapse = ","), points = pts, class = cls)
}
res <- cbind(cand[, c("GENE", "HGVSc", "inheritance")], t(sapply(seq_len(nrow(cand)), function(i) acmg(cand[i, ]))))
res <- res[order(-as.numeric(res$points)), ]
print(res, row.names = FALSE)

# YOUR TURN: re-run with DP >= 20; add a Mendelian-error check; compare with Python output.
