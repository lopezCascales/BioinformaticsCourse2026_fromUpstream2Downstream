# Chapter 03 — Cleaning messy metadata (base R)
# Run: Rscript ex03_metadata.R
# Simulates "merging five datasets on tumour stage".

meta <- data.frame(
  sample_id = c("S01", "S02", "s03 ", "S04", "S05", "S06", "S07", "S08"),
  study     = c("GSE1", "GSE1", "GSE2", "GSE2", "GSE3", "GSE3", "GSE4", "GSE5"),
  stage     = c("Stage II", "stage_2", "II", "Stage IIIa", "3", "stage iv", "NA", ""),
  sex       = c("Female", "F", "female", "M", "male", NA, "Male ", "unknown"),
  age       = c("54", "61 years", "47", "n/a", "70", "38", "59y", "66"),
  stringsAsFactors = FALSE
)
print(meta)

# ---------------------------------------------------------------
# 1. Harmonisation functions
# ---------------------------------------------------------------
missing_tokens <- c("", "na", "n/a", "unknown", "none", "null")

clean_text <- function(x) {
  x <- tolower(trimws(x))
  x[x %in% missing_tokens] <- NA
  x
}

harmonise_sex <- function(x) {
  x <- clean_text(x)
  out <- rep(NA_character_, length(x))
  out[x %in% c("f", "female")] <- "female"
  out[x %in% c("m", "male")]   <- "male"
  out
}

harmonise_stage <- function(x) {
  x <- clean_text(x)
  x <- gsub("stage|[ _]", "", x)          # "stage_2" -> "2", "stage iv" -> "iv"
  x <- sub("[abc]$", "", x)               # sub-stages: "iiia" -> "iii"
  roman <- c(i = 1, ii = 2, iii = 3, iv = 4)
  num <- suppressWarnings(as.integer(x))
  num[is.na(num) & x %in% names(roman)] <- roman[x[is.na(num) & x %in% names(roman)]]
  ifelse(is.na(num), NA, paste0("stage_", num))
}

harmonise_age <- function(x) {
  suppressWarnings(as.numeric(gsub("[^0-9.]", "", clean_text(x))))
}

clean <- transform(meta,
                   sample_id = toupper(trimws(sample_id)),
                   stage = harmonise_stage(stage),
                   sex = harmonise_sex(sex),
                   age = harmonise_age(age))
print(clean)

# ---------------------------------------------------------------
# 2. Validation (should ALWAYS come before analysis)
# ---------------------------------------------------------------
stopifnot(!any(duplicated(clean$sample_id)))
stopifnot(all(clean$stage %in% c(paste0("stage_", 1:4), NA)))

counts_cols <- c("S01", "S02", "S03", "S04", "S05", "S06", "S07", "S09")
cat("\nIn metadata but not in counts:", setdiff(clean$sample_id, counts_cols), "\n")
cat("In counts but not in metadata:", setdiff(counts_cols, clean$sample_id), "\n")

cat("\nMissing values per column:\n")
print(colSums(is.na(clean)))
cat("\nStage x study table:\n")
print(table(clean$stage, clean$study, useNA = "ifany"))

# ---------------------------------------------------------------
# YOUR TURN
# 1. Add a 'tissue' column with "colon", "Colon tissue", "COAD", "rectum"
#    and map it to UBERON IDs (colon = UBERON:0001155, rectum = UBERON:0001052).
# 2. Write a function that returns a table of "uncertain mappings" for a
#    human to review (AI assists, human validates).
# 3. Rewrite the validation checks with purrr::map() over a list of rules.
# ---------------------------------------------------------------
