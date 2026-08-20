# sandbox_singularity_runner.sh

The **primary wrapper** for running the Single Ancestry PRS Pipeline inside a **Singularity container** (`prsv2_latest.sif`). Designed for both SLURM HPC and local execution, with automatic bind-mount detection that only mounts directories present on the host system.

## Overview

The script:
1. Parses command-line flags and a shell-readable config file
2. Auto-discovers filesystem paths from the config and binds their top-level directories into the container
3. Launches `run_single_ancestry_PRS_pipeline.sh` inside the SIF via `singularity exec`

All dependencies (R 4.3.0, bigsnpr, PLINK, PRSice-2, VIPRS, Python, etc.) live inside the container — nothing needs to be installed on the host except Singularity/Apptainer. PRS-CSx and VIPRS run inside the container too; PRS-CSx additionally requires its cloned source repo (`path_code`) and LD reference panels (`path_ref_dir`) to be bind-mounted (auto-detected).

**PRSice-2 test evaluation** differs from C+T/LDpred2/lassosum2: the pipeline applies training-derived parameters (SNP set from PLINK clumping + best p-value threshold from PRSice2 `.prsice` / `.summary`) to test data via PRSice2 itself (`--no-clump --extract --fastscore --bar-levels --no-regress`), rather than re-running PRSice2 threshold search. Threshold is found by column name (`grep("Threshold|R2")`) to handle format variations across PRSice2 versions (`.prsice` has 8 columns: `Pheno Set Threshold R2 P Coefficient Standard.Error Num_SNP`). Falls back to `.summary` if `.prsice` has no data. Uses official PRSice2 scoring workflow and prevents model selection leak from test data.

## Prerequisites

- **Singularity** (or Apptainer) installed on the host
- **`prsv2_latest.sif`** — the pre-built container image, download instructions below
- A **config file** (see [Configuration](#configuration)) pointing to existing paths on the host

### Download Singularity Image Instructions

```bash
apptainer pull oras://ghcr.io/mainsqu33ze/gdcgenomicsqc/prsv2:latest
```

## Usage

```bash
# SLURM submission
sbatch sandbox_singularity_runner.sh --C config.txt -c -l -s -P

# Local execution
bash sandbox_singularity_runner.sh --C config.txt -c -l
```

### Flags

| Flag | Description |
|------|-------------|
| `-C <file>` / `--C <file>` | Path to shell-readable config file (required) |
| `--bind <paths>` | Comma-separated bind paths (overrides auto-detection) |
| `-c` | Run Clumping + Thresholding (C+T) |
| `-l` | Run LDpred2 |
| `-s` | Run lassosum2 |
| `-P` | Run PRSice-2 *(requires `-c`)* |
| `-S` | Skip summary statistics alignment (use with caution) |
| `-B` | Binary phenotype (case/control); omit for quantitative traits |
| `-x` | Run PRS-CSx (joint-ancestry; run once). Requires `anc1`/`anc2`, `training_sumstats_file`, `study_sample_anc2`, `path_code`, `path_ref_dir` |
| `-v` | Run VIPRS (single-ancestry; per-phenotype in multi-pheno mode). Requires `covariate_file_study_sample`, `viprs_ref_glob`, and either `bfile_gwas_input`+`covariate_file_gwas` (genotype mode) or `provided_sumstats` (provided-sumstats mode) |

## Configuration

The config file is a shell-readable file sourcing variables directly into the script. A full template is at `templates/single_anc_config.txt`.

```bash
summary_stats_file="/path/to/gwas_stats.tsv"
bim_file_path="/path/to/genotypes.bim"
study_sample="/path/to/genotype_prefix"
output_path="/path/to/results"
path_repo="/path/to/prs_pipeline"
gwas_pca_eigenvec_file="/path/to/pca.eigenvec"
afreq_file="/path/to/sample.afreq"
```

| Variable | Required | Description |
|----------|----------|-------------|
| `summary_stats_file` | yes | GWAS summary statistics (see [Input File Formats](#input-file-formats) below) |
| `summary_stats_files` | for multi | Comma-separated list for multi-phenotype mode (overrides `summary_stats_file`). Single entry + `multi_pheno_file` also triggers multi-mode |
| `multi_pheno_file` | for multi | Multi-phenotype file with header (see [Input File Formats](#input-file-formats)) |
| `phenotype_info_file` | no | External phenotype file (see [Input File Formats](#input-file-formats)); header **auto-detected and prepended if missing** (checks if first field is `FID`/`fid`) |
| `bim_file_path` | yes | `.bim` file for allele alignment |
| `study_sample` | yes | PLINK prefix (no extension) for the study cohort |
| `output_path` | yes | Directory for all results |
| `path_repo` | yes | Path to the cloned `prs_pipeline` repository |
| `gwas_pca_eigenvec_file` | no | PCA eigenvector file for covariates |
| `afreq_file` | **required** for LDpred2/lassosum2 | PLINK2 `.afreq` file; avoids unreliable MAF computation from genotype matrix |
| `n_total_gwas` | no (default: 31968) | GWAS sample size (used for `n_eff`) |
| `skip_ss_generation` | no (default: 0) | Set `1` to skip `prepare_sumstats.R` alignment |
| `ncores` | no (default: 16) | CPU cores for parallel LD computation. Must match Slurm `--cpus-per-task` |
| `ld_cache_dir` | no | Per-chromosome LD matrix cache directory (avoids recomputing on re-runs) |
| `ld_matrix_dir` | no | Pre-computed LD matrix directory (from `src/generate_ld_matrix.R`); takes priority over `ld_cache_dir` |
| `binary_flag` | no (default: F) | Set `T` for binary (case/control) phenotypes, `F` for quantitative |
| `test_sample` | no | PLINK prefix for held-out test data (triggers `score_test.sh` after training) |
| `test_pca_eigenvec_file` | no | PCA eigenvector file for test evaluation; if omitted, computed via `plink --pca 6` |
| `RUN_CT` | no | Set `true` to run C+T |
| `RUN_LDPRED2` | no | Set `true` to run LDpred2 |
| `RUN_LASSOSUM2` | no | Set `true` to run lassosum2 |
| `RUN_PRSice2` | no | Set `true` to run PRSice-2 (requires C+T) |
| `RUN_PRSCSX` | no | Set `true` to run PRS-CSx (joint-ancestry, run once). See [PRS-CSx](#prs-csx-joint-ancestry) |
| `RUN_VIPRS` | no | Set `true` to run VIPRS (per-phenotype in multi-pheno mode). See [VIPRS](#viprs) |
| `anc1` | for PRS-CSx | Target ancestry (e.g. `AFR`) |
| `anc2` | for PRS-CSx | Training/reference ancestry (e.g. `EUR`) |
| `target_sumstats_file` | no | Anc1 GWAS sumstats; defaults to `summary_stats_file` |
| `training_sumstats_file` | for PRS-CSx | Anc2 GWAS sumstats |
| `study_sample_anc2` | for PRS-CSx | Anc2 study-sample PLINK prefix (no extension) |
| `path_code` | for PRS-CSx | Path to cloned PRScsx repo (contains `PRScsx.py`) |
| `path_ref_dir` | for PRS-CSx | PRS-CSx LD reference panels directory (e.g. 1KG) |
| `bfile_gwas_input` | for VIPRS (genotype mode) | PLINK prefix whose genotypes are used to generate GWAS sumstats (`plink2 --glm`) |
| `covariate_file_gwas` | for VIPRS (genotype mode) | Covariate file for the GWAS step (FID IID covariates) |
| `provided_sumstats` | for VIPRS (provided-sumstats mode) | Path/glob to GWAS summary statistics (single file or `chr_*`). Expects the pipeline-standard layout `SNP CHR BP A1 A2 beta beta_se P n_eff` (same as `prepare_sumstats.R` output). Takes precedence over `bfile_gwas_input` when both are set. No GWAS genotypes required |
| `viprs_sumstats_format` | for VIPRS | Sumstats format passed to `viprs_fit`. Default `custom` = pipeline-standard layout, converted to VIPRS's native `magenpy` layout via `viprs_custom_sumstats_mapper` before fitting. Any native VIPRS format (`plink`, `plink2`, `magenpy`, `fastgwa`, ...) passes through unchanged |
| `viprs_custom_sumstats_mapper` | for VIPRS | Column rename map for the pipeline-standard → magenpy conversion (default `BP=POS,beta=BETA,beta_se=SE,P=PVAL,n_eff=N`) |
| `viprs_custom_sumstats_sep` | for VIPRS | Delimiter of the custom (pipeline-standard) sumstats file (default tab) |
| `viprs_gwas_sample_size` | for VIPRS | Optional overall GWAS sample size (passed as `--gwas-sample-size`; used if `N` not in the file) |
| `covariate_file_study_sample` | for VIPRS | Covariate file for evaluation (FID IID covariates) |
| `viprs_ref_glob` | for VIPRS | Glob for VIPRS LD reference panels (e.g. `.../ref_viprs/AFR/chr_*`) |

### Config-based method control

When `RUN_*` variables are defined in the config, no CLI method flags (`-c -l -s -P`) are needed — the config values take precedence (sourced before arg parsing). Example:

```bash
# Inside config.txt — controls which methods run
RUN_CT=true
RUN_LDPRED2=true
RUN_LASSOSUM2=false
RUN_PRSice2=true
RUN_PRSCSX=false
RUN_VIPRS=false
```

## End-to-End Example: Real Data

The typical workflow starts with cleaned PLINK files and GWAS summary statistics,
splits the genotype data into training and test sets, then runs the pipeline.

### 1. Prepare the data

If starting from raw PLINK data, use `genomic_preps.sh` to update phenotypes/sex,
split by ancestry, apply QC filters, and compute allele frequencies:

```bash
# Edit paths in genomic_preps.sh for your data, then:
bash src/genomic_preps.sh
# Produces: abcd_EUR_filtered, abcd_EUR_final (.bed/.bim/.fam + .afreq)
```

### 2. Split into train and test inside the container

Use `run_split_data.sh` to split PLINK files into random train/test subsets
inside `prsv2_latest.sif`. No host modules or conda environments needed —
all dependencies (PLINK, PLINK 2, Python) are provided by the container.

Accepts one or two PLINK inputs. With one (`-1` only), that single dataset
is split. With two (`-1` and `-2`), both are split independently.

Single-ancestry 2-way split (one input, train/test — default, `-v 0`):

```bash
# Sample lists only (fast; generate actual PLINK files separately if needed)
bash run_split_data.sh \
  -1 /path/to/study_sample \
  -r /path/to/prs_pipeline \
  -t 70 -T 30 -N

# Or generate PLINK subsets directly (may take longer):
sbatch run_split_data.sh \
  -1 /path/to/study_sample \
  -r /path/to/prs_pipeline \
  -t 70 -T 30
```

Two-ancestry split (two inputs):

```bash
bash run_split_data.sh \
  -1 /path/to/AFR_study_sample \
  -2 /path/to/EUR_study_sample \
  -r /path/to/prs_pipeline \
  -t 70 -T 30 -N
```

Sample lists are written alongside the input file(s) in
`randomization_ids_anc1/` (and `randomization_ids_anc2/` if `-2` is given):

```
/path/to/study_sample/
  randomization_ids_anc1/        # always created
    train_samples.txt
    test_samples.txt
    validation_samples.txt        # only if -v > 0
  randomization_ids_anc2/        # only if -2 was provided
    train_samples.txt
    test_samples.txt
```

When `-N` is omitted, `run_split_data.sh` also generates the actual PLINK
subsets (`.bed`/`.bim`/`.fam`) in the same directory as the original files.

After splitting, extract the actual PLINK files for training and evaluation
(the sample lists are in `randomization_ids_anc1/`):

```bash
# Extract training set
plink --bfile /path/to/study_sample \
  --keep /path/to/study_sample/randomization_ids_anc1/train_samples.txt \
  --make-bed --out /path/to/train

# Extract held-out test set
plink --bfile /path/to/study_sample \
  --keep /path/to/study_sample/randomization_ids_anc1/test_samples.txt \
  --make-bed --out /path/to/test

# Compute allele frequencies for the training set (needed by LDpred2/lassosum2)
plink2 --bfile /path/to/train --freq --out /path/to/train
# Produces: /path/to/train.afreq
```

Note: for two-ancestry splits, each ancestry gets its own sample lists.
The structure is identical under `randomization_ids_anc2/`.

### 3. Create the config file

Point the config at your training data and (optionally) the held-out test set:

```bash
# my_config.txt
summary_stats_file="/path/to/cleaned_sumstats.tsv"
bim_file_path="/path/to/train.bim"
study_sample="/path/to/train"           # PLINK prefix (no extension)
output_path="/path/to/results"
path_repo="/path/to/prs_pipeline"
afreq_file="/path/to/train.afreq"       # Required for LDpred2/lassosum2
n_total_gwas=50000                      # GWAS sample size
ncores=4                                # Match sandbox --cpus-per-task

# Optional test evaluation
test_sample="/path/to/test"
# test_pca_eigenvec_file="/path/to/test_pca.eigenvec"  # omit to auto-compute

# Methods to run
RUN_CT=true
RUN_LDPRED2=true
RUN_LASSOSUM2=false
RUN_PRSice2=true
```

### 4. Run the pipeline in the container

```bash
sbatch sandbox_singularity_runner.sh --C my_config.txt -c -l -P
```

Or with config-based method control (no CLI flags needed):

```bash
sbatch sandbox_singularity_runner.sh --C my_config.txt
```

If you need more CPUs (the container default is 4), override the Slurm header
via the template wrapper:

```bash
bash templates/sbatch_singlePRS_container.sh /path/to/prs_pipeline my_config.txt
```

## PRS-CSx (Joint-Ancestry)

PRS-CSx runs **once** per pipeline invocation (independent of the multi-phenotype loop). It requires a second ancestry's summary stats and study sample plus the PRS-CSx LD reference panels. Example config keys:

```bash
RUN_PRSCSX=true
anc1="AFR"
anc2="EUR"
target_sumstats_file="/path/to/anc1_gwas.txt"    # defaults to summary_stats_file if empty
training_sumstats_file="/path/to/anc2_gwas.txt"
study_sample_anc2="/path/to/anc2_study_sample"   # PLINK prefix (no extension)
path_code="/projects/standard/gdc/public/prs_methods/scripts/PRScsx"   # cloned PRScsx repo
path_ref_dir="/projects/standard/gdc/public/prs_methods/ref/ref_PRScsx/1kg_ref"
```

**Prerequisites:**
- Clone PRS-CSx repository: `git clone https://github.com/getian107/PRScsx`
- Download LD reference panels: Follow instructions in [PRS-CSx README](https://github.com/getian107/PRScsx/blob/master/README.md)
- Ensure `path_code` points to the cloned repository (contains `PRScsx.py`)
- Ensure `path_ref_dir` points to the downloaded LD reference panels
- `anc1`/`anc2` must be super populations: AFR, AMR, EAS, EUR, SAS

Notes:
- The anc1 inputs (`target_sumstats_file`, `study_sample`) are the pipeline's existing `summary_stats_file`/`study_sample` by default.
- The raw sumstats format expected by PRS-CSx is `SNP CHR A1 A2 BETA SE <N>` (sample size in the last column). Use the raw GWAS files, **not** the `prepare_sumstats.R` aligned output.
- `study_sample_anc2` must point to an **existing** PLINK prefix (no extension). If the prefix is missing, the plink2 scoring step fails with `Error: Failed to open .../EUR_simulation_study_sample_train_validate.fam: No such file or directory`. For the simulated EUR cohort the files are split (`EUR_simulation_study_sample_train` / `_val` / `_test`) — there is no combined `train_validate` file.
- Outputs land in `${output_path}/prs_pipeline/PRScsx/` with R² evaluation per ancestry (`<ANC>_PRS_sscore_Rsqr.txt`).
- In test-evaluation mode, each `PRScsx_<ANC>_combined_weights.txt` is also scored on `test_sample` and reported under `test_evaluation/`.

## VIPRS

VIPRS runs **per-phenotype** in multi-phenotype mode (single run in single-phenotype mode). It accepts GWAS summary statistics from **either** a provided file (recommended when the GWAS genotypes are unavailable) **or** from the GWAS cohort genotypes via `plink2 --glm`.

### Prerequisites

- Download VIPRS LD reference panels following [VIPRS documentation](https://shz9.github.io/viprs/download_ld/)
- Ensure `viprs_ref_glob` points to the downloaded LD reference panels (e.g., `/path/to/ref_viprs/AFR/chr_*`)
- For provided-sumstats mode: ensure summary statistics are in pipeline-standard layout (`SNP CHR BP A1 A2 beta beta_se P n_eff`)
- For genotype mode: ensure PLINK genotype files are available for the GWAS cohort

### Provided-sumstats mode (no GWAS genotypes needed)

`provided_sumstats` expects the pipeline-standard layout (`SNP CHR BP A1 A2 beta beta_se P n_eff` — the same as `prepare_sumstats.R` output and the `summary_stats_file` format above), as a single file or a per-chromosome `chr_*` glob. The runner converts it to VIPRS's native `magenpy` layout using `viprs_custom_sumstats_mapper`, then fits the model. Only the study-sample genotypes (`study_sample`/`bfile_study_sample`) are required for scoring:

```bash
RUN_VIPRS=true
provided_sumstats="/path/to/gwas_sumstats.txt"          # single file or chr_* glob
viprs_sumstats_format="custom"                          # 'custom' = pipeline-standard layout (converted to magenpy)
viprs_custom_sumstats_mapper="BP=POS,beta=BETA,beta_se=SE,P=PVAL,n_eff=N"
viprs_custom_sumstats_sep="\t"
# viprs_gwas_sample_size=31968                          # optional; used if N not in the file
covariate_file_study_sample="/path/to/study_covar.txt"  # FID IID covariates for viprs_evaluate
viprs_ref_glob="/projects/standard/gdc/public/prs_methods/ref/ref_viprs/AFR/chr_*"
```

Any native VIPRS sumstats format (`plink`, `plink2`, `magenpy`, `fastgwa`, ...) can be passed through unchanged by setting `viprs_sumstats_format` to that value.

### Genotype mode (requires GWAS genotypes)

```bash
RUN_VIPRS=true
bfile_gwas_input="/path/to/gwas_sample"          # PLINK prefix used to generate sumstats
covariate_file_gwas="/path/to/gwas_covar.txt"    # FID IID covariates for plink2 --glm
covariate_file_study_sample="/path/to/study_covar.txt"  # FID IID covariates for viprs_evaluate
viprs_ref_glob="/projects/standard/gdc/public/prs_methods/ref/ref_viprs/AFR/chr_*"
```

Notes:
- `provided_sumstats` takes precedence over `bfile_gwas_input` if both are set.
- Genotype mode passes the per-phenotype phenotype file (`${output_path}/gwas/study_sample_pheno.txt`) to `plink2 --glm --pheno` and to `viprs_evaluate`. This assumes the GWAS bfile IIDs match the pipeline phenotype file — true when the study sample is the GWAS cohort.
- Outputs land in `${output_path}/prs_pipeline/viprs/` (single-pheno) or `${output_path}/prs_pipeline/<PHENO>/viprs/` (multi-pheno): `VIPRS_EM.fit.gz`, `VIPRS_PGS.prs`, `viprs_evaluate_results.eval`. In provided-sumstats mode, the converted magenpy-layout files are under `<viprs_output_dir>/provided_sumstats_converted/`.
- In test-evaluation mode, `VIPRS_EM.fit.gz` is re-scored on `test_sample` via `viprs_score` and reported under `test_evaluation/`. The `.prs` output (FID IID PRS) is converted to the `FID IID SCORE` profile format by recovering FIDs from the test `.fam`. (A previous column-order bug in this conversion caused `Error: Merge produced 0 rows — FID/IID mismatch between profile, phenotype, and PCA files`; it is fixed in `src/score_test.sh`.)

## PROSPER (Joint-Ancestry)

PROSPER runs **once** after the phenotype loop (not per-phenotype). It requires external summary statistics for both training and target ancestries, plus a phenotype file.

### Helper Singularity Image

PROSPER requires a helper container image. Pull it and place it in the same directory as your cloned `prs_pipeline` repository:

```bash
apptainer pull oras://ghcr.io/mainsqu33ze/gdcgenomicsqc/singleprshelper:latest
```

### Config Keys

```bash
RUN_PROSPER=true
prosper_package="/path/to/PROSPER"                     # Path to PROSPER R package directory
prosper_training_sumstats="/path/to/EUR_gwas.txt"      # GWAS sumstats for training ancestry (format: rsid chr a1 a0 beta beta_se n_eff)
prosper_target_sumstats="/path/to/AFR_gwas.txt"        # GWAS sumstats for target ancestry (same format)
prosper_training_anc="EUR"                              # Training ancestry label
prosper_target_anc="AFR"                                # Target ancestry (must match study_sample ancestry)
study_sample_anc2="/path/to/EUR_study_sample"           # PLINK prefix for training ancestry samples
phenotype_info_file="/path/to/phenotypes.txt"           # External phenotype file (FID IID value)
```

Notes:
- PROSPER requires both training and target ancestry summary statistics in the format: `rsid chr a1 a0 beta beta_se n_eff`
- The `phenotype_info_file` is required for PROSPER (unlike other methods which can use `.fam` file phenotypes)
- PROSPER runs ONCE after the phenotype loop, not per-phenotype in multi-phenotype mode
- The `singleprshelper` `.sif` file must be in the same directory as `path_repo` (the cloned `prs_pipeline` repo)
- Outputs land in `${output_path}/prs_pipeline/prosper/` with R² evaluation
- Requires R packages: `dplyr`, `stringr`, `glmnet`, `survival`, `SuperLearner`

## Input File Formats

All input files are tab-separated (`.tsv`). Headers are **required** (auto-detected and prepended for `phenotype_info_file`; see below).

### Summary Statistics (`summary_stats_file`)

GWAS summary statistics with at minimum these columns:

```text
SNP	CHR	BP	A1	A2	beta	beta_se	P	n_eff
rs101	1	10001	G	A	0.012	0.005	0.0081	50000
rs102	1	10005	C	T	-0.008	0.004	0.0234	50000
```

Column mapping is flexible: `rsid`/`rs_id`/`rsids` for SNP, `pval` for P. The first step (`prepare_sumstats.R`) expects `beta` (lowercase) and `sebeta`/`beta_se` for SE. When `skip_ss_generation=1`, downstream R scripts also accept `BETA`/`eff` and `SE`.

### External Phenotype File (`phenotype_info_file`)

Single-phenotype file with 3+ columns. The pipeline uses **column 3** (first phenotype column) for analysis.

```text
FID	IID	phenotype
Sample1	ID001	1.24
Sample2	ID002	-0.87
Sample3	ID003	0.53
```

**Feature: Auto-Header Detection**
- If the file lacks a header (first field ≠ `FID`/`fid`), the pipeline auto-detects the column count and prepends `FID	IID	phenotype1	[phenotype2]	...`
- Works for **any number of columns** (1 phenotype or many)
- A log message confirms: `No header detected — prepending N-column header (FID, IID, phenotype1...phenotypeN)`
- **No requirement change:** the single-phenotype pipeline only uses column 3 regardless of how many columns exist. Use `multi_pheno_file` (see below) to run multiple phenotypes in a single pass.

### Multi-Phenotype File (`multi_pheno_file`)

Tab-separated file with FID, IID, and one or more phenotype columns. **Header is required** for column name lookup.

```text
FID	IID	phenoA	phenoB	phenoC
Sample1	ID001	1.24	0.53	-0.10
Sample2	ID002	-0.87	1.12	0.75
```

The pipeline extracts each named column into individual `study_sample_pheno.txt` files and runs all requested methods per phenotype.

**Trigger conditions:** multi-phenotype mode activates when `summary_stats_files` has ≥2 comma-separated entries OR a single entry combined with `multi_pheno_file`.

**1:1 matching required:** the number of summary stats files must equal the number of phenotype value columns (columns 3+). For example, 3 phenotype columns require 3 summary stats files:

```bash
summary_stats_files="/path/to/gwas_A.txt,/path/to/gwas_B.txt,/path/to/gwas_C.txt"
multi_pheno_file="/path/to/phenotypes.txt"
```

The pipeline validates this at runtime and exits with an error if the counts differ. Output goes to `${output_path}/prs_pipeline/<PHENO_NAME>/<METHOD>/`.

### Study Sample PLINK Files (`study_sample`)

Standard PLINK binary format (`.bed`/`.bim`/`.fam`). The `.fam` file provides the baseline phenotype (column 6) — used as a fallback when no external phenotype file is given.

### PCA Eigenvectors (`gwas_pca_eigenvec_file`)

PLINK2-format eigenvector file — 2 header columns (FID, IID) followed by PCs:

```text
FID	IID	PC1	PC2	PC3	PC4	PC5	PC6
Sample1	ID001	-0.021	0.015	0.003	-0.008	0.011	-0.004
```

### Allele Frequencies (`afreq_file`)

PLINK2 `.afreq` format:

```text
CHR	SNP	REF	ALT	ALT_FREQS	OBS_CT
1	rs101	G	A	0.350	50000
1	rs102	C	T	0.620	50000
```

**Required** for LDpred2 and lassosum2 to avoid unreliable MAF computation from the genotype matrix.

## Auto-Bind Mount Detection

The sandbox runner reads every config path variable and:

1. Strips quotes and extracts the path value
2. Extracts the **top-level root directory** (e.g., `/scratch.global` from `/scratch.global/baron063/...`)
3. Only binds that root if it **actually exists** on the host (`[[ -d "$root_dir" ]]`)
4. Deduplicates so each root is bound only once

This is more cautious than the production runner — it never binds a directory that isn't present on the current machine. Non-existent paths produce a warning to stderr and are silently skipped.

## Outputs

Results are written under `output_path/`:

```
output_path/
  gwas/
    CT_PRSice2_summary_stat_file.txt    # Aligned summary stats (after prepare_sumstats.R)
    study_sample_pheno.txt              # Phenotype file
  prs_pipeline/
    CT/              -- Clumping + Thresholding results
    LDpred2/         -- Bayesian PRS (infinitesimal + grid models)
    lassosum2/       -- Penalized regression grid results
    PRSice2/         -- PRSice-2 outputs (best, summary, plots, .snps for test scoring)
    PRScsx/          -- PRS-CSx joint-ancestry (only if RUN_PRSCSX)
                       PRScsx_<ANC>_combined_weights.txt, PRScsx_joint_<ANC>_score.sscore,
                       <ANC>_PRS_sscore_Rsqr.txt, <ANC>_adj_PRS_sscore_Rsqr.txt
    viprs/           -- VIPRS (only if RUN_VIPRS; under <PHENO>/ in multi-pheno mode)
                       VIPRS_EM.fit.gz, VIPRS_PGS.prs, viprs_evaluate_results.eval
    logs/            -- PRSice2.log (redirected here; last 50 lines on failure)
    test_evaluation/ -- Present only if test_sample was configured
                       <method>_results.txt, <method>_scores.txt
```

**Multi-phenotype** adds a phenotype-name subdirectory: `${output_path}/prs_pipeline/<PHENO_NAME>/<METHOD>/`.

**CPU note:** the sandbox runner Slurm header requests **4 CPUs** while the pipeline defaults to `ncores=16`. Set `ncores` in your config to match `--cpus-per-task` (e.g., `ncores=4`) to avoid CPU oversubscription.

**Walltime note:** PRS-CSx and VIPRS are heavier than the single-ancestry methods — standalone they request 5h/12h respectively (VIPRS runs a per-chromosome `plink2 --glm` GWAS internally). The sandbox header defaults to **20h**, which may be tight if all six methods run together. Override the Slurm header via `templates/sbatch_singlePRS_container.sh` (16c/64g/6h) or bump the header in `sandbox_singularity_runner.sh` as needed.

## Sandbox vs. Production Runner

`singularity_runner.sh` is **deprecated** — use `sandbox_singularity_runner.sh` for all new work.

| Aspect | `sandbox_singularity_runner.sh` **(primary)** | `singularity_runner.sh` (deprecated) |
|--------|-----------------------------------------------|--------------------------------------|
| Container SIF | `prsv2_latest.sif` (pull: `apptainer pull oras://ghcr.io/mainsqu33ze/gdcgenomicsqc/prsv2:latest`) | `singleprs_latest.sif` |
| Bind strategy | Top-level roots, existence-checked | Mount-point extraction, always binds `/projects` |
| SLURM header | Present (20h, 4c, 64g, `medium` partition) | Absent (manual/local use only) |
| Use case | Safer for shared/transient filesystems | Legacy — hardcoded for specific HPC environment |
