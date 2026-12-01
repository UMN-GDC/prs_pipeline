#!/bin/bash
#SBATCH --time=6:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64g
#SBATCH -p agsmall
#SBATCH -o prs_unified_%j.out
#SBATCH --job-name prs_pipeline

set -eu

# --- Defaults ---
RUN_CT=false
RUN_LDPRED2=false
RUN_LASSOSUM2=false
RUN_PRSice2=false

# Paths (Consolidated)
summary_stats_file="/projects/standard/gdc/public/prs_methods/data/Phenotypes/updated_summary_stats/updated_phenocode-aseg_lh_volume_Hippocampus.tsv"
bim_file_path="/projects/standard/gdc/public/prs_methods/data/simulated_1000G/anc1_plink_files/archived/AFR_simulation_gwas.bim"
study_sample="/projects/standard/gdc/public/prs_methods/data/simulated_1000G/anc1_plink_files/AFR_simulation_study_sample"
ld_study_sample=""
output_path="/projects/standard/gdc/public/prs_methods/data/simulated_1000G"
path_repo="/projects/standard/gdc/public/prs_methods/scripts/prs_pipeline"
path_plink1=""
path_plink2=""
n_total_gwas=31968
gwas_pca_eigenvec_file="/projects/standard/gdc/shared/abcdTest/04-globalAncestry/merged_dataset_pca.eigenvec"
skip_ss_generation=0
binary_flag=F # accepts T/F
ldpred2_h2=0.4
ldpred2_n_val=49
ldpred2_beta_se_file=""
ldpred2_rds_file=""
tuning_keep_file=""
testing_keep_file=""
tuning_pheno_file=""
testing_pheno_file=""
evaluation_covariate_file=""
evaluation_covariate_columns=""
evaluation_outcome_type="continuous"

# --- Environment ---
if command -v module >/dev/null 2>&1; then
    module load R/4.4.0-openblas-rocky8
    export R_LIBS_USER="/projects/standard/gdc/public/Ref/R"
fi

# bigsnpr parallelizes explicitly; keep BLAS single-threaded to prevent nested
# OpenBLAS and bigsnpr parallelism within the Slurm allocation.
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

# --- Pre-load config ---
conf_file=""
for ((i=1; i<=$#; i++)); do
    if [[ "${!i}" == "-C" ]]; then
        next_i=$((i + 1))
        conf_file="${!next_i:-}"
        break
    fi
done

if [[ -n "$conf_file" ]]; then
    if [[ -f "$conf_file" ]]; then
        echo "Loading config: $conf_file"
        source "$conf_file"
    else
        echo "Error: Config file $conf_file not found."
        exit 1
    fi
fi

if [[ -z "${ld_study_sample}" ]]; then
    ld_study_sample="${study_sample}"
fi

evaluate_heldout_prs() {
    local method="$1"
    local score_file="$2"
    local score_column="$3"
    local method_output_dir="$4"

    # This is optional so the legacy runner remains usable. When the protected
    # split is configured, all methods receive the same test endpoint.
    if [[ -z "${testing_pheno_file}" ]]; then
        return 0
    fi
    if [[ ! -s "${score_file}" ]]; then
        echo "Missing held-out PRS score file for ${method}: ${score_file}" >&2
        return 1
    fi
    if [[ ! -s "${path_repo}/src/evaluate_heldout_prs.R" ]]; then
        echo "Missing common held-out evaluator: ${path_repo}/src/evaluate_heldout_prs.R" >&2
        return 1
    fi

    local eval_args=(
        --score "${score_file}"
        --pheno "${testing_pheno_file}"
        --score-column "${score_column}"
        --method "${method}"
        --out "${method_output_dir}"
        --outcome-type "${evaluation_outcome_type}"
    )
    if [[ -n "${evaluation_covariate_file}" ]]; then
        [[ -n "${evaluation_covariate_columns}" ]] || {
            echo "evaluation_covariate_columns is required with evaluation_covariate_file." >&2
            return 1
        }
        eval_args+=(
            --covariates "${evaluation_covariate_file}"
            --covariate-columns "${evaluation_covariate_columns}"
        )
    fi
    Rscript "${path_repo}/src/evaluate_heldout_prs.R" "${eval_args[@]}"
}

# --- Usage ---
usage() {
    echo "Usage: $0 [-C config_file] [-c] [-l] [-s]"
    echo "  -C    Path to config file"
    echo "  -c    Run Clumping + Thresholding (C+T)"
    echo "  -l    Run LDpred2"
    echo "  -s    Run lassosum2"
    echo "  -P    Run PRSice2. *For this to run as intended (C+T) needs to be run as well.*"
    echo "  -S    Skip summary stats allignment step. Not recommended."
    echo "  -B    Include if you are using a binary phenotype."
    exit 1
}

# --- Arg Parser ---
while getopts "C:clsPSB" opt; do
    case "$opt" in
        C) ;; # Handled in pre-load step, but kept here so getopts doesn't complain
        c) RUN_CT=true ;;
        l) RUN_LDPRED2=true ;;
        s) RUN_LASSOSUM2=true ;;
        P) RUN_PRSice2=true ;;
        S) skip_ss_generation=1 ;;
        B) binary_flag=T ;;
        *) usage ;;
    esac
done

# If no flags provided, show usage
if [[ "$RUN_CT" == false && "$RUN_LDPRED2" == false && "$RUN_LASSOSUM2" == false && "$RUN_PRSice2" == false ]]; then
    usage
fi

if [[ "$RUN_CT" == false && "$RUN_PRSice2" == true ]]; then
    usage
fi

if [[ "$skip_ss_generation" == 0 ]]; then
  mkdir -p ${output_path}/gwas
    
  # 1. File Generation
  Rscript "${path_repo}/src/prepare_sumstats.R" \
    --input  ${summary_stats_file} \
    --bim "$bim_file_path" \
    --n_total "$n_total_gwas" \
    --output "${output_path}/gwas/CT_PRSice2_summary_stat_file.txt"
  summary_stats_file="${output_path}/gwas/CT_PRSice2_summary_stat_file.txt"
fi

mkdir -p "${output_path}/gwas"
awk '{print $1, $2, $6}' OFS="\t" ${study_sample}.fam > ${output_path}/gwas/study_sample_pheno.txt

BACKGROUND_PIDS=()
BACKGROUND_NAMES=()
RUN_STATUS=0

track_background_job() {
    BACKGROUND_PIDS+=("$1")
    BACKGROUND_NAMES+=("$2")
}

wait_for_background_jobs() {
    local i pid name
    for i in "${!BACKGROUND_PIDS[@]}"; do
        pid="${BACKGROUND_PIDS[$i]}"
        name="${BACKGROUND_NAMES[$i]}"
        if wait "$pid"; then
            echo "[$(date)] ${name} completed successfully."
        else
            echo "[$(date)] ERROR: ${name} failed." >&2
            RUN_STATUS=1
        fi
    done
    BACKGROUND_PIDS=()
    BACKGROUND_NAMES=()
}

# --- METHOD 1: Clumping + Thresholding (C+T) ---
if [[ "$RUN_CT" == true ]]; then
    (
    echo "[$(date)] Starting C+T Pipeline..."
    
    # 2. Config & Run
  mkdir -p ${output_path}/prs_pipeline/CT/temp
  CT_CONFIG="${output_path}/prs_pipeline/CT/temp/CT_temp_config.txt"
  cat <<EOF > "$CT_CONFIG"
study_sample=${study_sample}
sum_stats_file=${summary_stats_file}
phenotype_info_file=${output_path}/gwas/study_sample_pheno.txt
gwas_pca_eigenvec_file=${gwas_pca_eigenvec_file}
tuning_keep_file=${tuning_keep_file}
testing_keep_file=${testing_keep_file}
tuning_pheno_file=${tuning_pheno_file}
testing_pheno_file=${testing_pheno_file}
output_path=${output_path}
path_prs_pipeline=${path_repo}
path_plink1=${path_plink1}
path_plink2=${path_plink2}
EOF

  bash "${path_repo}/src/run_CT.sh" --c "$CT_CONFIG"
  evaluate_heldout_prs \
      "C+T" \
      "${output_path}/prs_pipeline/CT/CT_test_prs.tsv" \
      "SCORE" \
      "${output_path}/prs_pipeline/CT"
    )
fi

# --- METHOD 2: LDpred2 ---
if [[ "$RUN_LDPRED2" == true ]]; then
    (
    echo "[$(date)] Starting LDpred2 Pipeline..."
    mkdir -p "${output_path}/prs_pipeline/LDpred2"
    ldpred2_extra_args=(--h2 "$ldpred2_h2" --n_val "$ldpred2_n_val")
    if [[ -n "${ldpred2_beta_se_file}" ]]; then
        ldpred2_extra_args+=(--beta_se "$ldpred2_beta_se_file")
    fi
    if [[ -n "${ldpred2_rds_file}" ]]; then
        ldpred2_extra_args+=(--rds "$ldpred2_rds_file")
    fi
    echo "Running below
    Rscript ${path_repo}/src/run_LDpred2.R \
        --anc_bed ${ld_study_sample}.bed \
        --ss $summary_stats_file \
        --bim ${ld_study_sample}.bim \
        --h2 ${ldpred2_h2} \
        --n_val ${ldpred2_n_val} \
        --out ${output_path}/prs_pipeline/LDpred2/prs_method
        "
    Rscript "${path_repo}/src/run_LDpred2.R" \
        --anc_bed "${ld_study_sample}.bed" \
        --ss "$summary_stats_file" \
        --bim "${ld_study_sample}.bim" \
        --tuning_keep "${tuning_keep_file}" \
        --testing_keep "${testing_keep_file}" \
        --tuning_pheno "${tuning_pheno_file}" \
        --testing_pheno "${testing_pheno_file}" \
        "${ldpred2_extra_args[@]}" \
        --out "${output_path}/prs_pipeline/LDpred2/prs_method"
    evaluate_heldout_prs \
        "LDpred2-inf" \
        "${output_path}/prs_pipeline/LDpred2/prs_method_test_prs.tsv" \
        "ldpred2_inf" \
        "${output_path}/prs_pipeline/LDpred2"
    evaluate_heldout_prs \
        "LDpred2-grid" \
        "${output_path}/prs_pipeline/LDpred2/prs_method_test_prs.tsv" \
        "ldpred2_grid" \
        "${output_path}/prs_pipeline/LDpred2"
    )
fi

# --- METHOD 3: lassosum2 ---
if [[ "$RUN_LASSOSUM2" == true ]]; then
    (
    echo "[$(date)] Starting lassosum2 Pipeline..."
    mkdir -p "${output_path}/prs_pipeline/lassosum2"
    
    echo "Running below
    Rscript ${path_repo}/src/run_lassosum2.R \
        --anc_bed ${ld_study_sample}.bed \
        --ss $summary_stats_file \
        --bim ${ld_study_sample}.bim \
        --out ${output_path}/prs_pipeline/lassosum2/prs_method
        "

    Rscript "${path_repo}/src/run_lassosum2.R" \
        --anc_bed "${ld_study_sample}.bed" \
        --ss "$summary_stats_file" \
        --bim "${ld_study_sample}.bim" \
        --tuning_keep "${tuning_keep_file}" \
        --testing_keep "${testing_keep_file}" \
        --tuning_pheno "${tuning_pheno_file}" \
        --testing_pheno "${testing_pheno_file}" \
        --out "${output_path}/prs_pipeline/lassosum2/prs_method"
    evaluate_heldout_prs \
        "lassosum2" \
        "${output_path}/prs_pipeline/lassosum2/prs_method_test_prs.tsv" \
        "lassosum2" \
        "${output_path}/prs_pipeline/lassosum2"
    )
fi

# --- METHOD 4: PRSice2 ---
if [[ "$RUN_PRSice2" == true ]]; then
    (
    echo "[$(date)] Starting PRSice2 Pipeline..."
    mkdir -p "${output_path}/prs_pipeline/PRSice2"
    
    echo "Running below
    bash ${path_repo}/src/run_PRSice2.sh \
        $summary_stats_file \
        $study_sample \
        $binary_flag \
        ${output_path}/gwas/study_sample_pheno.txt \
        ${output_path} \
        ${path_repo}
        "

# phenotype_file has FID IID phenotype # as a column header 
    bash "${path_repo}/src/run_PRSice2.sh" \
        "$summary_stats_file" \
        "$study_sample" \
        "$binary_flag" \
        "${output_path}/gwas/study_sample_pheno.txt" \
        "${output_path}" \
        "${path_repo}"
    )
fi

echo "All requested PRS methods have completed successfully."
