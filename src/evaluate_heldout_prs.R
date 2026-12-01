#!/usr/bin/env Rscript

# Evaluate one locked PRS on the held-out cohort. This script is intentionally
# method-agnostic so a manuscript table uses the same endpoint for every PRS.

parse_args <- function(args) {
  parsed <- list()
  while (length(args) > 0L) {
    if (length(args) < 2L || !startsWith(args[[1]], "--")) {
      stop("Arguments must be supplied as --name value pairs.")
    }
    parsed[[sub("^--", "", args[[1]])]] <- args[[2]]
    args <- args[-c(1, 2)]
  }
  required <- c("score", "pheno", "score-column", "method", "out")
  missing <- required[!required %in% names(parsed)]
  if (length(missing)) stop("Missing argument(s): ", paste(missing, collapse = ", "))
  parsed
}

`%||%` <- function(x, y) if (is.null(x)) y else x

read_tsv <- function(path, label) {
  table <- read.table(path, header = TRUE, sep = "\t", check.names = FALSE,
                      stringsAsFactors = FALSE, comment.char = "")
  # PLINK 2 .sscore files label the first column #FID. Normalize this and the
  # common R-safe X.FID spelling so the evaluator works across methods.
  if (!"FID" %in% names(table) && "#FID" %in% names(table)) names(table)[names(table) == "#FID"] <- "FID"
  if (!"FID" %in% names(table) && "X.FID" %in% names(table)) names(table)[names(table) == "X.FID"] <- "FID"
  if (!all(c("FID", "IID") %in% names(table))) {
    stop(label, " must contain FID and IID columns: ", path)
  }
  table$FID <- as.character(table$FID)
  table$IID <- as.character(table$IID)
  if (anyDuplicated(table[c("FID", "IID")])) stop(label, " contains duplicate FID/IID pairs.")
  table
}

auc_rank <- function(y, score) {
  positive <- y == 1
  n_positive <- sum(positive)
  n_negative <- sum(!positive)
  if (n_positive == 0L || n_negative == 0L) return(NA_real_)
  (sum(rank(score, ties.method = "average")[positive]) - n_positive * (n_positive + 1) / 2) /
    (n_positive * n_negative)
}

args <- parse_args(commandArgs(trailingOnly = TRUE))
outcome_type <- args[["outcome-type"]] %||% "continuous"
if (!outcome_type %in% c("continuous", "binary")) stop("--outcome-type must be continuous or binary.")

score <- read_tsv(args$score, "Score file")
if (!args[["score-column"]] %in% names(score)) stop("Score column is absent: ", args[["score-column"]])
pheno <- read_tsv(args$pheno, "Phenotype file")
if (!"PHENO" %in% names(pheno)) stop("Phenotype file must contain PHENO.")
names(pheno)[names(pheno) == "PHENO"] <- "outcome"

data <- merge(pheno, score[c("FID", "IID", args[["score-column"]])], by = c("FID", "IID"), all = FALSE)
names(data)[names(data) == args[["score-column"]]] <- "prs_raw"
if (nrow(data) != nrow(pheno)) stop("Not every held-out phenotype participant has a PRS score.")
data$outcome <- suppressWarnings(as.numeric(data$outcome))
data$prs_raw <- suppressWarnings(as.numeric(data$prs_raw))
data <- data[is.finite(data$outcome) & is.finite(data$prs_raw), , drop = FALSE]
if (nrow(data) < 20L || sd(data$prs_raw) == 0) stop("Need at least 20 participants and a non-constant PRS.")
data$prs_sd <- as.numeric(scale(data$prs_raw))

covariate_names <- character()
if (!is.null(args$covariates)) {
  covariates <- read_tsv(args$covariates, "Covariate file")
  covariate_names <- strsplit(args[["covariate-columns"]] %||% "", ",", fixed = TRUE)[[1]]
  covariate_names <- trimws(covariate_names[nzchar(covariate_names)])
  if (!length(covariate_names)) stop("--covariate-columns is required when --covariates is supplied.")
  absent <- setdiff(covariate_names, names(covariates))
  if (length(absent)) stop("Covariate column(s) absent: ", paste(absent, collapse = ", "))
  data <- merge(data, covariates[c("FID", "IID", covariate_names)], by = c("FID", "IID"), all = FALSE)
  for (column in covariate_names) data[[column]] <- suppressWarnings(as.numeric(data[[column]]))
  data <- data[complete.cases(data[c("outcome", "prs_sd", covariate_names)]), , drop = FALSE]
}

base_rhs <- if (length(covariate_names)) paste(covariate_names, collapse = " + ") else "1"
base_formula <- as.formula(paste("outcome ~", base_rhs))
full_formula <- as.formula(paste("outcome ~", paste(c(covariate_names, "prs_sd"), collapse = " + ")))

if (outcome_type == "continuous") {
  base_fit <- lm(base_formula, data = data)
  full_fit <- lm(full_formula, data = data)
  base_r2 <- summary(base_fit)$r.squared
  full_summary <- summary(full_fit)
  full_r2 <- full_summary$r.squared
  incremental_r2 <- full_r2 - base_r2
  prs_coef <- full_summary$coefficients["prs_sd", ]
  likelihood_test <- anova(base_fit, full_fit)
  prs_p <- likelihood_test$`Pr(>F)`[2]
  primary_metric <- incremental_r2
  primary_name <- "incremental_r2"
  auc <- NA_real_
} else {
  if (!all(data$outcome %in% c(0, 1))) stop("Binary phenotype must be coded 0/1.")
  base_fit <- glm(base_formula, data = data, family = binomial())
  full_fit <- glm(full_formula, data = data, family = binomial())
  base_r2 <- 1 - base_fit$deviance / base_fit$null.deviance
  full_r2 <- 1 - full_fit$deviance / full_fit$null.deviance
  incremental_r2 <- full_r2 - base_r2
  prs_coef <- summary(full_fit)$coefficients["prs_sd", ]
  likelihood_test <- anova(base_fit, full_fit, test = "Chisq")
  prs_p <- likelihood_test$`Pr(>Chi)`[2]
  primary_metric <- incremental_r2
  primary_name <- "incremental_deviance_r2"
  auc <- auc_rank(data$outcome, predict(full_fit, type = "response"))
}

metrics <- data.frame(
  method = args$method,
  outcome_type = outcome_type,
  test_n = nrow(data),
  n_cases = if (outcome_type == "binary") sum(data$outcome == 1) else NA_integer_,
  base_r2 = base_r2,
  full_r2 = full_r2,
  incremental_r2 = incremental_r2,
  prs_beta_per_sd = prs_coef[["Estimate"]],
  prs_se = prs_coef[["Std. Error"]],
  prs_p = prs_p,
  auc = auc,
  primary_metric = primary_metric,
  primary_metric_name = primary_name,
  stringsAsFactors = FALSE
)

dir.create(args$out, recursive = TRUE, showWarnings = FALSE)
write.table(metrics, file.path(args$out, paste0(args$method, "_heldout_metrics.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data[c("FID", "IID", "outcome", "prs_raw", "prs_sd")],
            file.path(args$out, paste0(args$method, "_heldout_scores.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
message(args$method, ": ", primary_name, "=", signif(primary_metric, 5), "; n=", nrow(data))
