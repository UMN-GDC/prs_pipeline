#!/usr/bin/env Rscript

# Select a C+T p-value threshold using the shared tuning cohort, then evaluate
# that locked threshold exactly once in the shared testing cohort.

parse_args <- function(args) {
  result <- list()
  while (length(args) > 0L) {
    if (length(args) < 2L || !startsWith(args[[1]], "--")) {
      stop("Arguments must be supplied as --name value pairs.")
    }
    result[[sub("^--", "", args[[1]])]] <- args[[2]]
    args <- args[-c(1, 2)]
  }
  required <- c("tuning-prefix", "testing-prefix", "tuning-pheno", "testing-pheno", "out")
  missing <- required[!required %in% names(result)]
  if (length(missing) > 0L) stop("Missing argument(s): ", paste(missing, collapse = ", "))
  result
}

read_pheno <- function(path) {
  dat <- read.table(path, header = TRUE, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
  if (!all(c("FID", "IID", "PHENO") %in% names(dat))) stop("Phenotype file must contain FID, IID, PHENO: ", path)
  dat[, c("FID", "IID", "PHENO")]
}

read_profiles <- function(prefix, pheno) {
  files <- Sys.glob(paste0(prefix, ".*.profile"))
  if (length(files) == 0L) stop("No PLINK .profile files found for prefix: ", prefix)
  result <- lapply(files, function(path) {
    # Require the decimal portion so 0.05 and 0.5 remain distinct thresholds.
    threshold <- sub("^.*\\.([0-9]+\\.[0-9]+)\\.profile$", "\\1", basename(path))
    if (!grepl("^[0-9]+\\.[0-9]+$", threshold)) {
      stop("Could not parse p-value threshold from profile: ", path)
    }
    score <- read.table(path, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
    if (!all(c("FID", "IID", "SCORE") %in% names(score))) stop("Invalid profile: ", path)
    merged <- merge(pheno, score[, c("FID", "IID", "SCORE")], by = c("FID", "IID"))
    if (nrow(merged) != nrow(pheno)) stop("Profile does not cover all phenotype rows: ", path)
    fit <- lm(PHENO ~ SCORE, data = merged)
    coefficient <- summary(fit)$coefficients["SCORE", ]
    data.frame(
      threshold = as.numeric(threshold),
      r2 = summary(fit)$r.squared,
      beta = coefficient[["Estimate"]],
      se = coefficient[["Std. Error"]],
      p = coefficient[["Pr(>|t|)"]],
      n = nrow(merged),
      profile = path,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, result)
}

args <- parse_args(commandArgs(trailingOnly = TRUE))
tuning <- read_profiles(args[["tuning-prefix"]], read_pheno(args[["tuning-pheno"]]))
testing <- read_profiles(args[["testing-prefix"]], read_pheno(args[["testing-pheno"]]))

selected <- tuning$threshold[which.max(tuning$r2)]
test_selected <- testing[testing$threshold == selected, ]
if (nrow(test_selected) != 1L) stop("Could not identify exactly one held-out profile for threshold ", selected)

dir.create(args$out, recursive = TRUE, showWarnings = FALSE)
write.table(tuning, file.path(args$out, "CT_tuning_candidates.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(testing, file.path(args$out, "CT_testing_candidates.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

metric <- data.frame(
  method = "C+T",
  selected_threshold = selected,
  tuning_r2 = max(tuning$r2),
  test_r2 = test_selected$r2,
  test_beta = test_selected$beta,
  test_se = test_selected$se,
  test_p = test_selected$p,
  test_n = test_selected$n,
  stringsAsFactors = FALSE
)
write.table(metric, file.path(args$out, "CT_fair_metrics.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Keep the selected test score for auditing and optional calibration plots.
selected_profile <- test_selected$profile[[1]]
score <- read.table(selected_profile, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
write.table(score[, c("FID", "IID", "SCORE")], file.path(args$out, "CT_test_prs.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

message("C+T selected threshold ", selected, " on tuning R2=", signif(metric$tuning_r2, 5),
        "; held-out test R2=", signif(metric$test_r2, 5))
