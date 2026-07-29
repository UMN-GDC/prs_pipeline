#!/usr/bin/env Rscript

Sys.setenv(OMP_NUM_THREADS = "1")
Sys.setenv(OPENBLAS_NUM_THREADS = "1")
Sys.setenv(MKL_NUM_THREADS = "1")

library(argparse)
library(bigsnpr)
library(ggplot2)
library(dplyr)
library(bigreadr)
library(data.table)

options(bigstatsr.check.parallel = FALSE)
options(bigstatsr.check.args = FALSE)

# Helper for safe regression tuning on validation set
eval_score <- function(x, y_val) {
  if (all(is.na(x)) || sd(x, na.rm = TRUE) == 0) return(NA_real_)
  valid <- !is.na(y_val) & !is.na(x)
  if (sum(valid) < 5 || sd(y_val[valid]) == 0) return(NA_real_)
  fit <- tryCatch(lm(y_val[valid] ~ x[valid]), error = function(e) NULL)
  if (is.null(fit)) return(NA_real_)
  co <- summary(fit)$coefficients
  if (nrow(co) < 2) return(NA_real_)
  return(co[2, 3]) # t-statistic
}

parser <- ArgumentParser(description='lassosum2 Pipeline for Polygenic Risk Scores')

parser$add_argument("--anc_bed", type="character", help="Path to the plink bed file")
parser$add_argument("--rds", type="character", help="Path to the .rds file")
parser$add_argument("--bim", type="character", required=TRUE, help="Path to the .bim file")
parser$add_argument("--ss", type="character", required=TRUE, help="Path to summary statistics")
parser$add_argument("--beta_se", type="character", help="Optional: separate table with beta_se/SE")
parser$add_argument("--afreq", type="character", help="Path to PLINK2 .afreq file")
parser$add_argument("--pheno", type="character", help="Path to phenotype file")

parser$add_argument("--n_val", type="integer", default=49, help="Number of samples for validation")
parser$add_argument("--seed", type="integer", default=1, help="Seed for validation/test split")
parser$add_argument("--out", type="character", default="lassosum2_out", help="Prefix for output files")
parser$add_argument("--ncores", type="integer", default=1, help="Number of CPU cores")
parser$add_argument("--ld-cache-dir", type="character", help="Directory to cache/reuse per-chromosome LD matrices")
parser$add_argument("--ld-matrix-dir", type="character", help="Directory with pre-computed LD matrix")

args <- parser$parse_args()

tryCatch({
  
  if (!is.null(args$anc_bed)) {
    rds_path <- if (!is.null(args$rds)) args$rds else sub("\\.bed$", ".rds", args$anc_bed)
    bk_path  <- sub("\\.bed$", ".bk", args$anc_bed)
    
    if (!file.exists(rds_path)) {
      if (file.exists(bk_path)) file.remove(bk_path)
      message("Converting .bed to .rds format...")
      snp_readBed(args$anc_bed)
    }
    args$rds <- rds_path 
  }
  
  if (is.null(args$rds)) stop("Error: You must provide either --anc_bed or --rds.")
  
  obj.bigSNP <- snp_attach(args$rds)
  G      <- obj.bigSNP$genotypes
  CHR_id <- obj.bigSNP$map$chromosome
  POS_id <- obj.bigSNP$map$physical.pos
  y      <- obj.bigSNP$fam$affection
  NCORES <- args$ncores
  
  if (!is.null(args$pheno)) {
    message("Reading phenotype from: ", args$pheno)
    pheno <- fread2(args$pheno)
    colnames(pheno)[1:3] <- c("FID", "IID", "pheno")
    
    fam <- obj.bigSNP$fam
    fam_key   <- paste(fam$family.ID, fam$sample.ID, sep = "_")
    pheno_key <- paste(pheno$FID, pheno$IID, sep = "_")
    
    m <- match(fam_key, pheno_key)
    if (any(is.na(m))) {
      warning("Missing phenotypes for ", sum(is.na(m)), " individuals in the genotype set.")
    }
    
    y <- pheno$pheno[m]
    message("Successfully matched ", sum(!is.na(y)), " / ", length(y), " individuals to phenotype data.")
  }
  
  bim.file <- fread2(args$bim, select = c(1, 4, 5, 6))
  colnames(bim.file) <- c("chr", "pos", "bim.a1", "bim.a0")
  
  message("Reading summary statistics from: ", args$ss)
  ss_raw <- fread2(args$ss)
  
  sumstats <- ss_raw %>%
    rename(
      rsid  = any_of(c("SNP", "rsid", "ID")),
      pos   = any_of(c("BP", "pos", "position")),
      chr   = any_of(c("CHR", "chr", "chromosome")),
      a1    = any_of(c("A1", "a1", "allele1")),
      beta  = any_of(c("BETA", "beta", "eff")),
      n_eff = any_of(c("n_eff", "NMISS", "N"))
    )
  
  if ("TEST" %in% colnames(sumstats)) {
    sumstats <- sumstats %>% filter(TEST == "ADD")
  }
  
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
  
  req_cols <- c("chr", "pos", "a1", "beta", "beta_se", "n_eff")
  missing <- setdiff(req_cols, colnames(sumstats))
  if (length(missing) > 0) {
    stop("Missing required columns in summary stats: ", paste(missing, collapse = ", "))
  }
  
  sumstats <- sumstats %>%
    inner_join(bim.file, by = c("chr", "pos")) %>%
    mutate(a0 = ifelse(a1 == bim.a1, bim.a0, bim.a1)) %>%
    select(chr, rsid, pos, a1, a0, beta, beta_se, n_eff)
  message("SNPs matching between Summary Stats and BIM: ", nrow(sumstats))
  
  if (!is.null(args$ld_matrix_dir)) {
    message("Aligning sumstats with pre-computed LD matrix map...")
    map <- readRDS(file.path(args$ld_matrix_dir, "map.rds"))
  } else {
    map <- setNames(obj.bigSNP$map[-3], c("chr", "rsid", "pos", "a1", "a0"))
  }
  df_beta <- snp_match(sumstats, map, join_by_pos = FALSE)
  
  if ("genetic.dist" %in% names(obj.bigSNP$map) && !all(is.na(obj.bigSNP$map$genetic.dist))) {
    POS2 <- obj.bigSNP$map$genetic.dist
  } else {
    POS2 <- obj.bigSNP$map$physical.pos / 1e6
  }
  
  ind.row <- rows_along(G)
  
  if (!is.null(args$afreq)) {
    message("Reading allele frequencies from: ", args$afreq)
    afreq <- fread2(args$afreq)
    m <- match(df_beta$rsid, afreq$ID)
    maf <- pmin(afreq$ALT_FREQS[m], 1 - afreq$ALT_FREQS[m])
    maf[is.na(m)] <- NA
  } else if (!is.null(args$ld_matrix_dir) && "af_UKBB" %in% names(map)) {
    message("Using reference panel MAF (af_UKBB)...")
    af_ukbb <- map$af_UKBB[df_beta$`_NUM_ID_`]
    maf <- pmin(af_ukbb, 1 - af_ukbb)
  } else if (is.null(args$ld_matrix_dir)) {
    message("Computing MAF from genotype matrix...")
    maf <- snp_MAF(G, ind.row = ind.row, ind.col = df_beta$`_NUM_ID_`, ncores = NCORES)
  } else {
    message("Deriving target genotype indices for MAF...")
    target_map <- setNames(obj.bigSNP$map[-3], c("chr", "rsid", "pos", "a1", "a0"))
    df_beta_no_idx <- df_beta %>% select(-any_of(c("_NUM_ID_", "_ORD_")))
    df_target_tmp <- tryCatch(snp_match(df_beta_no_idx, target_map, join_by_pos = FALSE), error = function(e) NULL)
    if (!is.null(df_target_tmp)) {
      maf_target <- snp_MAF(G, ind.row = ind.row, ind.col = df_target_tmp$`_NUM_ID_`, ncores = NCORES)
      maf <- rep(NA_real_, nrow(df_beta))
      maf[df_target_tmp$`_NUM_ID_.ss`] <- maf_target
    } else {
      maf <- rep(0.1, nrow(df_beta))
    }
  }
  
  maf_thr <- 1 / sqrt(length(ind.row))
  df_beta <- df_beta[maf > maf_thr & !is.na(maf), ]
  
  CHRS <- 1:22
  df_beta <- df_beta[df_beta$chr %in% CHRS, ]
  message("Autosomes 1-22 after MAF filter: ", nrow(df_beta))
  
  if (nrow(df_beta) == 0) {
    stop("No variants remain after MAF + autosome filtering.")
  }
  
  tmp <- tempfile(tmpdir = "temp_ld")
  dir.create("temp_ld", showWarnings = FALSE)
  corr <- NULL
  keep_idx <- logical(nrow(df_beta))
  
  if (!is.null(args$ld_matrix_dir)) {
    message("Loading pre-computed LD matrix from: ", args$ld_matrix_dir)
    ld_map <- readRDS(file.path(args$ld_matrix_dir, "map.rds"))
    
    for (chr in CHRS) {
      ind.chr <- which(df_beta$chr == chr)
      if (length(ind.chr) < 2) next
      
      map_chr_idx <- which(ld_map$chr == chr)
      
      local_idx <- match(df_beta$`_NUM_ID_`[ind.chr], map_chr_idx)
      bad <- which(is.na(local_idx))
      if (length(bad) > 0) {
        local_idx <- local_idx[-bad]
        ind.chr <- ind.chr[-bad]
      }
      if (length(local_idx) < 2) next
      
      keep_idx[ind.chr] <- TRUE
      corr0_full <- readRDS(file.path(args$ld_matrix_dir, sprintf("chr%d_corr.rds", chr)))
      corr0 <- corr0_full[local_idx, local_idx]
      
      if (any(is.na(corr0))) corr0[is.na(corr0)] <- 0
      corr0 <- corr0 + diag(ncol(corr0)) * 1e-5
      
      if (is.null(corr)) {
        corr <- as_SFBM(corr0, tmp, compact = TRUE)
      } else {
        corr$add_columns(corr0, nrow(corr))
      }
    }
  } else {
    for (chr in CHRS) {
      ind.chr <- which(df_beta$chr == chr)
      ind.chr2 <- df_beta$`_NUM_ID_`[ind.chr]
      if (length(ind.chr2) < 2) next
      
      keep_idx[ind.chr] <- TRUE
      corr0 <- snp_cor(G, ind.col = ind.chr2, size = 3/1000, infos.pos = POS2[ind.chr2], ncores = NCORES)
      
      if (any(is.na(corr0))) corr0[is.na(corr0)] <- 0
      corr0 <- corr0 + diag(ncol(corr0)) * 1e-5
      
      if (is.null(corr)) {
        corr <- as_SFBM(corr0, tmp, compact = TRUE)
      } else {
        corr$add_columns(corr0, nrow(corr))
      }
    }
  }
  
  df_beta <- df_beta[keep_idx, ]
  message("Variants in LD matrix: ", nrow(df_beta))
  
  if (is.null(corr) || nrow(df_beta) != ncol(corr)) {
    stop("Mismatch between df_beta rows and corr cols after LD construction.")
  }
  
  # --- Align with G ---
  if (!is.null(args$ld_matrix_dir)) {
    message("Aligning lassosum2 variants with target genotype dataset G...")
    target_map <- setNames(obj.bigSNP$map[-3], c("chr", "rsid", "pos", "a1", "a0"))
    
    clean_cols <- c("chr", "pos", "a0", "a1", "beta", "beta_se", "p", "n_eff", "rsid")
    df_beta_clean <- as.data.frame(df_beta) %>% select(any_of(clean_cols))
    df_beta_clean$beta <- 1 # dummy beta to derive sign flipping
    
    df_target <- snp_match(df_beta_clean, target_map, join_by_pos = FALSE)
    
    target_id <- df_target$`_NUM_ID_`    # Column indices in G
    local_id  <- df_target$`_NUM_ID_.ss` # Row indices in df_beta
    flip      <- df_target$beta          # Allele flip direction (+1 or -1)
  } else {
    target_id <- df_beta$`_NUM_ID_`
    local_id  <- seq_len(nrow(df_beta))
    flip      <- rep(1, nrow(df_beta))
  }
  
  set.seed(args$seed)
  n_total <- nrow(G)
  
  # Filter validation split to samples with NON-MISSING phenotype
  valid_pheno_idx <- which(!is.na(y))
  if (length(valid_pheno_idx) < 10) stop("Too few samples with non-missing phenotype data.")
  
  n_val <- min(args$n_val, floor(length(valid_pheno_idx) / 3))
  if (n_val < 2) stop("Too few valid phenotype samples for validation split.")
  ind.val  <- sample(valid_pheno_idx, n_val)
  ind.test <- setdiff(rows_along(G), ind.val)
  
  beta_lassosum2 <- snp_lassosum2(corr, df_beta, ncores = NCORES)
  beta_lassosum2_target <- beta_lassosum2[local_id, , drop = FALSE] * flip
  
  pred_grid <- big_prodMat(G, beta_lassosum2_target, ind.col = target_id)
  
  scores <- apply(pred_grid[ind.val, , drop = FALSE], 2, function(x) eval_score(x, y[ind.val]))
  
  best_idx <- which.max(scores)
  
  if (length(best_idx) == 0 || is.na(best_idx) || all(is.na(scores))) {
    message("WARNING: All lassosum2 grid scores are NA. Skipping weight export.")
    prs_all <- rep(NA_real_, n_total)
  } else {
    prs_all <- pred_grid[, best_idx]
    
    # Export weights ONLY if a valid model was found
    map_sub <- obj.bigSNP$map[target_id, ]
    weights <- data.frame(
      SNP  = as.character(map_sub$marker.ID),
      A1   = as.character(map_sub$allele1),
      BETA = beta_lassosum2_target[, best_idx],
      stringsAsFactors = FALSE
    )
    write.table(weights, paste0(args$out, "_weights.txt"),
                sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
  }
  
  prs_report <- data.frame(
    FID = obj.bigSNP$fam$family.ID,
    IID = obj.bigSNP$fam$sample.ID,
    PRS = prs_all
  )
  fwrite(prs_report, paste0(args$out, "_individual_scores.txt"), sep = "\t", row.names = FALSE)
  
  message("Success! Individual scores saved to: ", paste0(args$out, "_individual_scores.txt"))
  
}, error = function(e) {
  message("\n========== ERROR IN run_lassosum2.R ==========")
  message("Condition: ", conditionMessage(e))
  dump.frames("lassosum2_dump", to.file = TRUE)
  stop(e)
})