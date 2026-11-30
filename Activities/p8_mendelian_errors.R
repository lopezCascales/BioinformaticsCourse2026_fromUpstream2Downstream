# Problem 8 — Mendelian error rate per trio (base R). Run: Rscript p8_mendelian_errors.R
set.seed(8)
alle <- function(gt) if (grepl("\\.", gt)) NULL else as.integer(strsplit(gt, "[/|]")[[1]])

is_mendelian <- function(c, m, f, chrom, sex) {
  c <- alle(c); m <- alle(m); f <- alle(f)
  if (chrom == "chrX" && sex == "M") {
    if (is.null(c) || is.null(m)) return(NA)
    return(length(unique(c)) == 1 && c[1] %in% m)
  }
  if (is.null(c) || is.null(m) || is.null(f)) return(NA)
  (c[1] %in% m && c[2] %in% f) || (c[2] %in% m && c[1] %in% f)
}

simulate <- function() {
  vars <- c(paste0("chr", sample(22, 400, TRUE), ":", sample(1e8, 400)), paste0("chrX:", sample(1e8, 50)))
  rows <- list()
  for (fam in c("FAM1", "FAM2", "FAM3")) for (v in vars) {
    x <- startsWith(v, "chrX"); m <- runif(2) < 0.4; f <- runif(2) < 0.4
    child <- if (x) sample(m, 1) else c(sample(m, 1), sample(f, 1))
    if (fam == "FAM3" && !x) f <- runif(2) < 0.4          # unrelated father
    g <- function(t) if (length(t) == 2) paste(sort(as.integer(t)), collapse = "/") else as.character(as.integer(t))
    fg <- if (x) g(f[1]) else g(f)
    gts <- c(proband = g(child), mother = g(m), father = fg)
    err <- runif(3) < 0.005 & grepl("/", gts); gts[err] <- sample(c("0/0", "0/1", "1/1"), sum(err), TRUE)
    gts[runif(3) < 0.02] <- "./."
    rows[[length(rows) + 1]] <- data.frame(family = fam, variant = v, t(gts))
  }
  do.call(rbind, rows)
}

df <- simulate()
rep <- do.call(rbind, lapply(split(df, df$family), function(d) {
  ok <- mapply(is_mendelian, d$proband, d$mother, d$father, sub(":.*", "", d$variant), "M")
  inf <- ok[!is.na(ok)]
  data.frame(family = d$family[1], sites = length(inf), errors = sum(!inf),
             error_rate = round(mean(!inf), 3), flag = ifelse(mean(!inf) > 0.05, "CHECK PARENTAGE", ""))
}))
print(rep, row.names = FALSE)

stopifnot(is_mendelian("0/1", "0/0", "1/1", "chr1", "M"), !is_mendelian("1/1", "0/1", "0/0", "chr1", "M"),
          is.na(is_mendelian("0/1", "./.", "0/0", "chr1", "M")), is_mendelian("1", "0/1", "0", "chrX", "M"),
          !is_mendelian("1", "0/0", "1", "chrX", "M"), rep$flag[rep$family == "FAM3"] != "",
          rep$flag[rep$family == "FAM1"] == "")
cat("all tests passed\n")
