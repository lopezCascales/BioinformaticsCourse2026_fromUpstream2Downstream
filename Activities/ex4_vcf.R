# Exercise 4 — Quick VCF summary (base R)
# Run: Rscript ex4_vcf.R data/variants.vcf

args <- commandArgs(trailingOnly = TRUE)
path <- if (length(args)) args[1] else "data/variants.vcf"

vcf <- read.delim(path, comment.char = "#", header = FALSE,
                  col.names = c("CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"),
                  colClasses = "character")
vcf <- vcf[vcf$FILTER == "PASS", ]

# One row per alternative allele
alts <- strsplit(vcf$ALT, ",")
long <- data.frame(REF = rep(vcf$REF, lengths(alts)), ALT = unlist(alts))

long$type <- with(long, ifelse(nchar(REF) == 1 & nchar(ALT) == 1, "SNV",
                       ifelse(nchar(ALT) > nchar(REF), "insertion",
                       ifelse(nchar(ALT) < nchar(REF), "deletion", "MNV"))))
print(table(long$type))
cat("multi-allelic:", sum(lengths(alts) > 1), "\n")

snv <- long[long$type == "SNV", ]
is_ti <- paste(snv$REF, snv$ALT) %in% c("A G", "G A", "C T", "T C")
cat(sprintf("Ti=%d Tv=%d Ti/Tv=%.2f\n", sum(is_ti), sum(!is_ti), sum(is_ti) / sum(!is_ti)))

# With Bioconductor: VariantAnnotation::readVcf(); on the command line: bcftools stats
