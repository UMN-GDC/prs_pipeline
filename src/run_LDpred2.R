#!/usr/bin/env Rscript

local_lib <- "/Users/saonli/R25_preparing_materials/.Rlibs"
if (dir.exists(local_lib)) {
  .libPaths(c(local_lib, .libPaths()))
}
slurm_cpus <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1")))
if (is.na(slurm_cpus) || slurm_cpus < 1L) slurm_cpus <- 1L
options(bigstatsr.ncores.max = slurm_cpus)

# Prevent bigsnpr workers from competing with multithreaded OpenBLAS.
try(bigparallelr::set_blas_ncores(1L), silent = TRUE)
options(default.nproc.blas = 1L, bigstatsr.check.parallel.blas = FALSE)

library(bigsnpr)
library(ggplot2)
library(dplyr)
library(bigreadr)

normalize_chr <- function(x) {
  suppressWarnings(as.integer(as.character(x)))
}

parse_args_simple <- function(argv) {
  args <- list(
    anc_bed = NULL,
    rds = NULL,
    bim = NULL,
    ss = NULL,
    beta_se = NULL,
    tuning_keep = NULL,
    testing_keep = NULL,
    tuning_pheno = NULL,
    testing_pheno = NULL,
    h2 = 0.4,
    n_val = 49L,
    out = "ldpred2_out"
  )
  i <- 1L
  while (i <= length(argv)) {
    key <- argv[[i]]
    if (!startsWith(key, "--")) stop("Unexpected argument: ", key)
    if (i == length(argv)) stop("Missing value for argument: ", key)
    val <- argv[[i + 1L]]
    name <- sub("^--", "", key)
    if (!(name %in% names(args))) stop("Unknown argument: ", key)
    if (name %in% c("h2")) val <- as.numeric(val)
    if (name %in% c("n_val")) val <- as.integer(val)
    args[[name]] <- val
    i <- i + 2L
  }
  if (is.null(args$bim)) stop("Missing required argument: --bim")
  if (is.null(args$ss)) stop("Missing required argument: --ss")
  args
}

args <- parse_args_simple(commandArgs(trailingOnly = TRUE))

`%||%` <- function(x, y) if (is.null(x)) y else x

read_keep_indices <- function(path, fam) {
  keep <- read.table(path, header = FALSE, stringsAsFactors = FALSE)
  if (ncol(keep) < 2L) stop("Keep file must contain FID and IID: ", path)
  fid_col <- intersect(c("family.ID", "FID"), names(fam))
  iid_col <- intersect(c("sample.ID", "IID"), names(fam))
  if (length(fid_col) != 1L || length(iid_col) != 1L) stop("Cannot identify FID/IID columns in bigSNP family metadata.")
  fam_key <- paste(fam[[fid_col]], fam[[iid_col]], sep = "\r")
  keep_key <- paste(keep[[1]], keep[[2]], sep = "\r")
  indices <- match(keep_key, fam_key)
  if (anyNA(indices) || anyDuplicated(indices)) stop("Keep file does not map one-to-one to the genotype sample order: ", path)
  indices
}

read_locked_phenotype <- function(path, fam, indices, label) {
  if (is.null(path) || !nzchar(path) || !file.exists(path)) {
    stop("Missing ", label, " phenotype file: ", path)
  }
  pheno <- read.table(path, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
  if (!all(c("FID", "IID", "PHENO") %in% names(pheno))) {
    stop(label, " phenotype file must contain FID, IID, and PHENO: ", path)
  }
  fid_col <- intersect(c("family.ID", "FID"), names(fam))
  iid_col <- intersect(c("sample.ID", "IID"), names(fam))
  fam_key <- paste(fam[[fid_col]], fam[[iid_col]], sep = "\r")
  pheno_key <- paste(pheno$FID, pheno$IID, sep = "\r")
  matched <- match(fam_key[indices], pheno_key)
  if (anyNA(matched)) stop(label, " phenotype does not match all selected IDs: ", path)
  values <- suppressWarnings(as.numeric(pheno$PHENO[matched]))
  if (any(!is.finite(values))) stop(label, " phenotype has non-finite values: ", path)
  values
}

fair_split <- nzchar(args$tuning_keep %||% "") && nzchar(args$testing_keep %||% "")
if (xor(nzchar(args$tuning_keep %||% ""), nzchar(args$testing_keep %||% ""))) {
  stop("Provide both --tuning_keep and --testing_keep, or neither for legacy behavior.")
}

# --- 2. DATA LOADING & CONVERSION ---

if (!is.null(args$anc_bed)) {
  rds_path <- if (!is.null(args$rds)) args$rds else sub("\\.bed$", ".rds", args$anc_bed)
  if (!file.exists(rds_path)) {
    message("Converting .bed to .rds format...")
    snp_readBed(args$anc_bed)
  }
  args$rds <- rds_path 
}

if (is.null(args$rds)) stop("Error: You must provide either --anc_bed or --rds.")

obj.bigSNP <- snp_attach(args$rds)
G      <- snp_fastImputeSimple(obj.bigSNP$genotypes, method = "mean2")
CHR_id <- obj.bigSNP$map$chromosome
POS_id <- obj.bigSNP$map$physical.pos
fam    <- obj.bigSNP$fam
NCORES <- slurm_cpus
if (fair_split) {
  ind.val <- read_keep_indices(args$tuning_keep, fam)
  ind.test <- read_keep_indices(args$testing_keep, fam)
  y_val <- read_locked_phenotype(args$tuning_pheno, fam, ind.val, "Tuning")
  y_test <- read_locked_phenotype(args$testing_pheno, fam, ind.test, "Testing")
} else {
  y <- fam$affection
  ind.val <- sample(nrow(G), args$n_val)
  ind.test <- setdiff(rows_along(G), ind.val)
  y_val <- y[ind.val]
  y_test <- y[ind.test]
}

# Load BIM for alignment
bim.file <- fread2(args$bim, select = c(1, 4, 5, 6))
colnames(bim.file) <- c("chr", "pos", "bim.a1", "bim.a0")
bim.file <- bim.file %>%
  mutate(
    chr = normalize_chr(chr),
    pos = as.integer(pos),
    bim.a1 = toupper(as.character(bim.a1)),
    bim.a0 = toupper(as.character(bim.a0))
  ) %>%
  filter(!is.na(chr), chr %in% 1:22, !is.na(pos))

# --- 3. SUMMARY STATISTICS PROCESSING ---

message("Reading summary statistics from: ", args$ss)
ss_raw <- fread2(args$ss)

# Map common GWAS headers to internal names
sumstats <- ss_raw %>%
  rename(
    rsid  = any_of(c("SNP", "rsid", "ID")),
    pos   = any_of(c("BP", "bp", "pos", "position")),
    chr   = any_of(c("CHR", "chr", "chromosome")),
    a1    = any_of(c("A1", "a1", "allele1")),
    beta  = any_of(c("BETA", "beta", "eff")),
    n_eff = any_of(c("n_eff", "NMISS", "N"))
  )

# Only filter by TEST if the column actually exists (e.g., PLINK outputs)
if ("TEST" %in% colnames(sumstats)) {
  sumstats <- sumstats %>% filter(TEST == "ADD")
}

sumstats <- sumstats %>%
  mutate(
    chr = normalize_chr(chr),
    pos = as.integer(pos),
    a1 = toupper(as.character(a1)),
    beta = as.numeric(beta),
    n_eff = as.numeric(n_eff)
  ) %>%
  filter(!is.na(chr), chr %in% 1:22, !is.na(pos))

# Logic for SE (Standard Error)
if (!is.null(args$beta_se)) {
  message("Merging with external SE file: ", args$beta_se)
  beta_se_tab <- fread2(args$beta_se) %>% 
    rename(rsid = any_of(c("SNP", "rsid")), 
           beta_se = any_of(c("SE", "beta_se", "beta_se_tab"))) %>%
    select(rsid, beta_se)
  
  sumstats <- sumstats %>% inner_join(beta_se_tab, by = "rsid")
} else {
  message("Extracting SE from primary summary stat file...")
  sumstats <- sumstats %>% rename(beta_se = any_of(c("SE", "beta_se")))
}
sumstats <- sumstats %>% mutate(beta_se = as.numeric(beta_se))

# Ensure required columns exist after mapping
req_cols <- c("chr", "pos", "a1", "beta", "beta_se", "n_eff")
missing <- setdiff(req_cols, colnames(sumstats))
if (length(missing) > 0) {
  stop("Missing required columns in summary stats: ", paste(missing, collapse = ", "))
}

# Merge with BIM to get a0 (reference allele)
sumstats <- sumstats %>%
  inner_join(bim.file, by = c("chr", "pos")) %>%
  mutate(a0 = ifelse(a1 == bim.a1, bim.a0, bim.a1)) %>%
  select(chr, pos, a1, a0, beta, beta_se, n_eff)

# --- 4. PREPARE FOR LDPRED2 ---

map <- setNames(obj.bigSNP$map[-3], c("chr", "rsid", "pos", "a1", "a0"))
map <- map %>%
  mutate(
    chr = normalize_chr(chr),
    pos = as.integer(pos),
    a1 = toupper(as.character(a1)),
    a0 = toupper(as.character(a0))
  ) %>%
  filter(!is.na(chr), chr %in% 1:22, !is.na(pos))
df_beta <- tryCatch(snp_match(sumstats, map, join_by_pos = TRUE), error = function(e) NULL)
if (!is.null(df_beta)) {
  df_beta <- df_beta %>%
    mutate(chr = normalize_chr(chr), pos = as.integer(pos)) %>%
    filter(!is.na(chr), chr %in% 1:22, !is.na(pos))
}
if (is.null(df_beta) || nrow(df_beta) == 0) {
  message("snp_match() returned no variants; falling back to direct chr/pos join.")
  map_fallback <- map %>%
    mutate(`_NUM_ID_` = dplyr::row_number()) %>%
    select(chr, pos, rsid, a1, a0, `_NUM_ID_`)
  df_beta <- sumstats %>%
    inner_join(map_fallback, by = c("chr", "pos", "a1", "a0"))
}

POS2 <- obj.bigSNP$map$genetic.dist
ind.row <- rows_along(G)
maf_rows <- if (fair_split) ind.val else ind.row
maf <- snp_MAF(G, ind.row = maf_rows, ind.col = df_beta$`_NUM_ID_`, ncores = NCORES)
maf_thr <- 1 / sqrt(length(ind.row))
df_beta <- df_beta[maf > maf_thr, ]

# --- 5. COMPUTE LD MATRIX ---

tmp <- tempfile(tmpdir = "temp_ld")
dir.create("temp_ld", showWarnings = FALSE)
corr <- NULL
ld <- NULL

for (chr in 1:22) {
  ind.chr <- which(df_beta$chr == chr)
  ind.chr2 <- df_beta$`_NUM_ID_`[ind.chr]
  if (length(ind.chr2) < 2) next

  # Print progress for each chromosome
  message(paste("Processing Chromosome:", chr, "| SNPs:", length(ind.chr2)))
  
  corr0 <- snp_cor(G, ind.row = maf_rows, ind.col = ind.chr2, size = 3/1000, infos.pos = POS2[ind.chr2], ncores = NCORES)

  if (is.null(corr)) {
    ld <- Matrix::colSums(corr0^2)
    corr <- as_SFBM(corr0, tmp, compact = TRUE)
  } else {
    ld <- c(ld, Matrix::colSums(corr0^2))
    corr$add_columns(corr0, nrow(corr))
  }
}

# --- 6. RUN MODELS ---

# Infinitesimal Model
beta_inf <- snp_ldpred2_inf(corr, df_beta, h2 = args$h2)
pred_inf <- big_prodVec(G, beta_inf, ind.row = ind.test, ind.col = df_beta$`_NUM_ID_`)
r2_inf   <- unname(pcor(pred_inf, y_test, NULL)[1])

# Grid Model
h2_seq <- round(args$h2 * c(0.7, 1, 1.4), 4)
p_seq  <- signif(seq_log(1e-4, 1, length.out = 10), 2)
params <- expand.grid(p = p_seq, h2 = h2_seq, sparse = c(FALSE, TRUE))

beta_grid <- snp_ldpred2_grid(corr, df_beta, params, ncores = NCORES)
pred_grid <- big_prodMat(G, beta_grid, ind.col = df_beta[["_NUM_ID_"]])

# Tuning on Validation set
params$score <- apply(pred_grid[ind.val, ], 2, function(x) {
  if (all(is.na(x))) return(NA)
  summary(lm(y_val ~ x))$r.squared
})

# Save Grid Plot
p <- ggplot(params, aes(x = p, y = score, color = as.factor(h2))) +
  geom_point() + geom_line() + scale_x_log10() +
  facet_wrap(~ sparse) + labs(title="LDpred2 Grid Search Tuning")
ggsave(paste0(args$out, "_grid_plot.png"), p)

# Best Grid Prediction
best_grid_idx <- which.max(params$score)
pred_grid_best <- big_prodVec(G, beta_grid[, best_grid_idx], ind.row = ind.test, ind.col = df_beta[["_NUM_ID_"]])
r2_grid <- unname(pcor(pred_grid_best, y_test, NULL)[1])

# --- 7. OUTPUT RESULTS ---

results <- data.frame(
  Method = c("Infinitesimal", "Grid"),
  R2 = c(r2_inf^2, r2_grid^2)
)
write.csv(results, paste0(args$out, "_performance.csv"), row.names = FALSE)

if (fair_split) {
  fam <- obj.bigSNP$fam
  fid_col <- intersect(c("family.ID", "FID"), names(fam))[[1]]
  iid_col <- intersect(c("sample.ID", "IID"), names(fam))[[1]]
  test_score <- data.frame(
    FID = fam[[fid_col]][ind.test],
    IID = fam[[iid_col]][ind.test],
    ldpred2_inf = pred_inf,
    ldpred2_grid = pred_grid_best
  )
  write.table(test_score, paste0(args$out, "_test_prs.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  metrics <- data.frame(
    method = c("LDpred2-inf", "LDpred2-grid"),
    tuning_r2 = c(NA_real_, max(params$score, na.rm = TRUE)),
    test_r2 = c(r2_inf^2, r2_grid^2),
    test_n = length(ind.test)
  )
  write.table(metrics, paste0(args$out, "_fair_metrics.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
}

message("Success! Results saved with prefix: ", args$out)
