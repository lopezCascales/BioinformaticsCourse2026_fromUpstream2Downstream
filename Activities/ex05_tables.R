# Chapter 05 — Processing files and tables (R: base + data.table)
# Run: Rscript ex05_tables.R   (run ex05_tables.py first, or this script writes the inputs)
# Requires: data.table (CRAN)

library(data.table)
dir.create("data", showWarnings = FALSE)
set.seed(5)

if (!file.exists("data/counts.tsv")) {
  genes <- c("ENSG00000111640.15", "ENSG00000141510.18", "ENSG00000146648.20",
             "ENSG00000105974.12", "ENSG00000999999.1", "ENSG00000280071.3")
  m <- matrix(rpois(24, 200), 6, dimnames = list(genes, paste0("S", 1:4)))
  fwrite(data.table(gene_id = genes, m), "data/counts.tsv", sep = "\t")
  fwrite(data.table(gene_id = c("ENSG00000111640", "ENSG00000141510", "ENSG00000146648",
                                "ENSG00000105974", "ENSG00000280071"),
                    symbol = c("GAPDH", "TP53", "EGFR", "CAV1", "GAPDH")),
         "data/annotation.tsv", sep = "\t")
  fwrite(data.table(sample = c("S1 ", "S2", "S3", "S4"),
                    condition = c("ctrl", "ctrl", "treat", "treat")),
         "data/samplesheet.tsv", sep = "\t")
}

# 1. Read with explicit types, clean keys ----------------------------------
counts <- fread("data/counts.tsv", colClasses = c(gene_id = "character"))
annot  <- fread("data/annotation.tsv", colClasses = "character")
sheet  <- fread("data/samplesheet.tsv", colClasses = "character", strip.white = FALSE)
sheet[, sample := trimws(sample)]
counts[, gene_id := sub("\\.[0-9]+$", "", gene_id)]
stopifnot(!anyDuplicated(counts$gene_id))
samples <- setdiff(names(counts), "gene_id")

cat("Unmapped genes:", counts[!annot, on = "gene_id"]$gene_id, "\n")   # anti-join

# 2. One-to-many mapping ----------------------------------------------------
print(annot[symbol %in% symbol[duplicated(symbol)]])
joined <- annot[counts, on = "gene_id", nomatch = NULL]               # inner join
by_symbol <- joined[, lapply(.SD, sum), by = symbol, .SDcols = samples]
cat(sprintf("Rows: %d Ensembl -> %d mapped -> %d symbols\n",
            nrow(counts), nrow(joined), nrow(by_symbol)))

# 3. Wide -> long, join, group-by ------------------------------------------
long <- melt(by_symbol, id.vars = "symbol", variable.name = "sample",
             value.name = "count", variable.factor = FALSE)
long <- sheet[long, on = "sample"]
stopifnot(!anyNA(long$condition))
print(long[, .(mean = mean(count), sd = round(sd(count), 1)), by = .(symbol, condition)])

# 4. Round trip --------------------------------------------------------------
back <- dcast(long, symbol ~ sample, value.var = "count")
setkey(back, symbol); setkey(by_symbol, symbol)
stopifnot(all.equal(back, by_symbol, check.attributes = FALSE))
cat("Round trip wide -> long -> wide: OK\n")

# tidyverse equivalents:
# tidyr::pivot_longer(by_symbol, -symbol, names_to = "sample", values_to = "count")
# dplyr::anti_join(counts, annot, by = "gene_id")
# dplyr::left_join(long, sheet, by = "sample", relationship = "many-to-one")

# YOUR TURN
# 1. Keep the Ensembl ID with the highest mean instead of summing.
# 2. Time fread("data/big.tsv.gz") vs read.delim(gzfile(...)).
# 3. Build a SummarizedExperiment (Bioconductor) from by_symbol + sheet.
