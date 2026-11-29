# Exercise 3 — BED (0-based, half-open) vs GFF (1-based, closed). Base R.
# Run: Rscript ex3_coordinates.R

gff <- read.delim("data/features.gff3", comment.char = "#", header = FALSE,
                  col.names = c("seqid", "source", "type", "start", "end",
                                "score", "strand", "phase", "attr"))
gff$name <- sub(".*ID=([^;]+).*", "\\1", gff$attr)

bed <- read.delim("data/features.bed", header = FALSE,
                  col.names = c("chrom", "start", "end", "name", "score", "strand"))

gff$bed_start <- gff$start - 1
gff$bed_end   <- gff$end
m <- merge(gff, bed, by = "name", suffixes = c("_gff", "_bed"))
m$ok <- m$bed_start == m$start_bed & m$bed_end == m$end_bed
print(m[, c("name", "start_gff", "end_gff", "bed_start", "bed_end", "ok")])
stopifnot(all(m$ok))

# Note: GenomicRanges (Bioconductor) works in 1-based closed coordinates;
# rtracklayer::import("x.bed") already adds 1 to start for you.
# YOUR TURN: implement overlaps() for BED and for GFF and test the edges.
