# Problem 5 — Reconcile LIMS vs sample sheet vs sex check (base R). Run: Rscript p5_samplesheet_reconcile.R
lims <- read.csv(text = "sample_id,patient,index,sex
DNA-001,PAT-A,ACGTACGT,F
DNA-002,PAT-B,TGCATGCA,M
dna-003 ,PAT-C,GGGGCCCC,F
DNA-004,PAT-D,CCCCGGGG,M
DNA-006,PAT-F,AATTCCGG,F", strip.white = FALSE)
sheet <- read.csv(text = "Sample_ID,index
DNA-001,ACGTACGT
DNA-002,TGCATGCA
DNA-003,GGGGCCCC
DNA-004,CCCCGGGA
DNA-005,TTTTAAAA
DNA-005,TTTTAAAA")
sexcheck <- read.csv(text = "sample_id,inferred_sex
DNA-001,F
DNA-002,F
DNA-003,F
DNA-004,M")

norm_id <- function(x) toupper(trimws(x))
lims$sample_id <- norm_id(lims$sample_id); sheet$sample_id <- norm_id(sheet$Sample_ID)
rep <- data.frame(issue = character(), sample_id = character(), detail = character())
add <- function(i, s, d) rep[nrow(rep) + 1, ] <<- c(i, s, d)

for (s in unique(sheet$sample_id[duplicated(sheet$sample_id)])) add("DUPLICATE", s, "in sample sheet")
for (s in unique(lims$sample_id[duplicated(lims$sample_id)])) add("DUPLICATE", s, "in LIMS")
for (s in setdiff(lims$sample_id, sheet$sample_id)) add("MISSING_IN_SHEET", s, "in LIMS only")
for (s in setdiff(sheet$sample_id, lims$sample_id)) add("MISSING_IN_LIMS", s, "on sample sheet only")
m <- merge(lims, sheet[!duplicated(sheet$sample_id), c("sample_id", "index")], by = "sample_id",
           suffixes = c("_lims", "_sheet"))
for (i in which(m$index_lims != m$index_sheet))
  add("INDEX_MISMATCH", m$sample_id[i], paste("LIMS", m$index_lims[i], "vs sheet", m$index_sheet[i]))
sx <- merge(lims, transform(sexcheck, sample_id = norm_id(sample_id)), by = "sample_id")
for (i in which(sx$sex != sx$inferred_sex))
  add("SEX_MISMATCH", sx$sample_id[i], sprintf("declared %s, inferred %s", sx$sex[i], sx$inferred_sex[i]))
print(rep)

key <- paste(rep$issue, rep$sample_id)
stopifnot(all(c("DUPLICATE DNA-005", "MISSING_IN_SHEET DNA-006", "MISSING_IN_LIMS DNA-005",
                "INDEX_MISMATCH DNA-004", "SEX_MISMATCH DNA-002") %in% key),
          !"MISSING_IN_SHEET DNA-003" %in% key)
cat("all tests passed\n")
