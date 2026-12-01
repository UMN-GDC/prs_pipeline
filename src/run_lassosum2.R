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
    ss = NULL,
    bim = NULL,
    beta_se = NULL,
    tuning_keep = NULL,
    testing_keep = NULL,
    tuning_pheno = NULL,
    testing_pheno = NULL,
    n_val = 49L,
    seed = 1L,
    out = "lassosum_out"
  )
  i <- 1L
  while (i <= length(argv)) {
    key <- argv[[i]]
    if (!startsWith(key, "--")) stop("Unexpected argument: ", key)
    if (i == length(argv)) stop("Missing value for argument: ", key)
    val <- argv[[i + 1L]]
    name <- sub("^--", "", key)
    if (!(name %in% names(args))) stop("Unknown argument: ", key)
    if (name %in% c("n_val", "seed")) val <- as.integer(val)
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

# --- 2. DATA LOADING ---
if (!is.null(args$anc_bed)) {
  rds_path <- if (!is.null(args$rds)) args$rds else sub("\\.bed$", ".rds", args$anc_bed)
  if (!file.exists(rds_path)) {
    snp_readBed(args$anc_bed)
  }
  args$rds <- rds_path
}

obj.bigSNP <- snp_attach(args$rds)
G      <- snp_fastImputeSimple(obj.bigSNP$genotypes, method = "mean2")
fam    <- obj.bigSNP$fam
NCORES <- slurm_cpus
if (fair_split) {
  ind.val <- read_keep_indices(args$tuning_keep, fam)
  ind.test <- read_keep_indices(args$testing_keep, fam)
  y_val <- read_locked_phenotype(args$tuning_pheno, fam, ind.val, "Tuning")
  y_test <- read_locked_phenotype(args$testing_pheno, fam, ind.test, "Testing")
} else {
  y <- fam$affection
  set.seed(args$seed)
  ind.val <- sample(nrow(G), args$n_val)
  ind.test <- setdiff(rows_along(G), ind.val)
  y_val <- y[ind.val]
  y_test <- y[ind.test]
}

# --- 3. SUMMARY STATS PREPARATION (Adjusted for your new columns) ---
# Use fread2 to handle the 9-column file
qassoc <- bigreadr::fread2(args$ss) 

# Apply the same mapping logic from the LDpred2 script
sumstats_mapped <- qassoc %>%
  rename(
    rsid  = any_of(c("SNP", "rsid", "ID")),
    pos   = any_of(c("BP", "bp", "pos", "position")),
    chr   = any_of(c("CHR", "chr", "chromosome")),
    a1    = any_of(c("A1", "a1", "allele1")),
    beta  = any_of(c("BETA", "beta", "eff")),
    n_eff = any_of(c("n_eff", "NMISS", "N"))
  )

if ("TEST" %in% colnames(sumstats_mapped)) {
  sumstats_mapped <- sumstats_mapped %>% filter(TEST == "ADD")
}

sumstats_mapped <- sumstats_mapped %>%
  mutate(
    chr = normalize_chr(chr),
    pos = as.integer(pos),
    a1 = toupper(as.character(a1)),
    beta = as.numeric(beta),
    n_eff = as.numeric(n_eff)
  ) %>%
  filter(!is.na(chr), chr %in% 1:22, !is.na(pos))

bim.file <- bigreadr::fread2(args$bim, select = c(1, 4, 5, 6))
colnames(bim.file) <- c("chr", "pos", "bim.a1", "bim.a0")
bim.file <- bim.file %>%
  mutate(
    chr = normalize_chr(chr),
    pos = as.integer(pos),
    bim.a1 = toupper(as.character(bim.a1)),
    bim.a0 = toupper(as.character(bim.a0))
  ) %>%
  filter(!is.na(chr), chr %in% 1:22, !is.na(pos))

# Handle SE logic exactly as in the SS processing
if (!is.null(args$beta_se)) {
  beta.se.tab <- bigreadr::fread2(args$beta_se) %>% 
    rename(rsid = any_of(c("SNP", "rsid")), 
           beta_se = any_of(c("SE", "beta_se"))) %>%
    select(rsid, beta_se)
  
  sumstats <- sumstats_mapped %>% inner_join(beta.se.tab, by = "rsid")
} else {
  sumstats <- sumstats_mapped %>% rename(beta_se = any_of(c("SE", "beta_se")))
}
sumstats <- sumstats %>% mutate(beta_se = as.numeric(beta_se))

# Final alignment
sumstats <- sumstats %>%
  inner_join(bim.file, by = c("chr", "pos")) %>%
  mutate(a0 = ifelse(a1 == bim.a1, bim.a0, bim.a1)) %>%
  select(chr, pos, a1, a0, beta, beta_se, n_eff)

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

# MAF Filtering
maf_rows <- if (fair_split) ind.val else rows_along(G)
maf <- snp_MAF(G, ind.row = maf_rows, ind.col = df_beta$`_NUM_ID_`, ncores = NCORES)
df_beta <- df_beta[maf > (1 / sqrt(nrow(G))), ]

# --- 4. LD MATRIX COMPUTATION (Original Loop) ---
tmp <- tempfile(tmpdir = "temp_ld_lassosum")
dir.create("temp_ld_lassosum", showWarnings = FALSE)
POS2 <- obj.bigSNP$map$genetic.dist
corr <- NULL

for (chr in 1:22) {
  ind.chr <- which(df_beta$chr == chr)
  ind.chr2 <- df_beta$`_NUM_ID_`[ind.chr]
  if (length(ind.chr2) < 2) next
    
  # Print progress for each chromosome
  message(paste("Processing Chromosome:", chr, "| SNPs:", length(ind.chr2)))
  
  corr0 <- snp_cor(G, ind.row = maf_rows, ind.col = ind.chr2, size = 3/1000, infos.pos = POS2[ind.chr2], ncores = NCORES)
    
  if (is.null(corr)) {
    corr <- as_SFBM(corr0, tmp, compact = TRUE)
  } else {
    corr$add_columns(corr0, nrow(corr))
  }
}

# --- 5. LASSOSUM2 MODELING ---
beta_lassosum2 <- snp_lassosum2(corr, df_beta, ncores = NCORES)
params2 <- attr(beta_lassosum2, "grid_param")

pred_grid2 <- big_prodMat(G, beta_lassosum2, ind.col = df_beta[["_NUM_ID_"]])
params2$score <- apply(pred_grid2[ind.val, ], 2, function(x) {
  if (all(is.na(x))) return(NA)
  summary(lm(y_val ~ x))$r.squared
})

# --- 6. RESULTS ---
p <- ggplot(params2, aes(x = lambda, y = score, color = as.factor(delta))) +
  theme_bigstatsr() + geom_point() + geom_line() + scale_x_log10() +
  labs(title = "lassosum2 Tuning", y = "Z-Score", color = "delta")
ggsave(paste0(args$out, "_lassosum_plot.png"), p)

best_idx <- which.max(params2$score)
best_beta <- beta_lassosum2[, best_idx]
pred_test <- big_prodVec(G, best_beta, ind.row = ind.test, ind.col = df_beta[["_NUM_ID_"]])
test_r2 <- unname(pcor(pred_test, y_test, NULL)[1])^2

write.csv(params2, paste0(args$out, "_grid_params.csv"), row.names = FALSE)
cat(paste("Best Test R2:", test_r2, "\n"), file = paste0(args$out, "_final_res.txt"))
write.csv(
  data.frame(Method = "lassosum2", R2 = test_r2),
  paste0(args$out, "_performance.csv"),
  row.names = FALSE
)

if (fair_split) {
  fam <- obj.bigSNP$fam
  fid_col <- intersect(c("family.ID", "FID"), names(fam))[[1]]
  iid_col <- intersect(c("sample.ID", "IID"), names(fam))[[1]]
  test_score <- data.frame(
    FID = fam[[fid_col]][ind.test],
    IID = fam[[iid_col]][ind.test],
    lassosum2 = pred_test
  )
  write.table(test_score, paste0(args$out, "_test_prs.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  metrics <- data.frame(
    method = "lassosum2",
    tuning_r2 = max(params2$score, na.rm = TRUE),
    test_r2 = test_r2,
    test_n = length(ind.test)
  )
  write.table(metrics, paste0(args$out, "_fair_metrics.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
}

unlink("temp_ld_lassosum", recursive = TRUE)
message(paste0("Success! Best Test R2: ", round(test_r2, 4)))
