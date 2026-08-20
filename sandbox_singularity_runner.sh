#!/bin/bash
#SBATCH --time=20:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64g
#SBATCH -p medium
#SBATCH -o prs_unified_%j.out
#SBATCH --job-name prs_pipeline

# Wrapper script to run PRS pipeline with Singularity container
# Works on both SLURM HPC and local machines

set -eu

#SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
#SIF_PATH="${SCRIPT_DIR}/prsv2_latest.sif"
ENV_NAME="singlePRS"

usage() {
    echo "Usage: $0 [singularity options] [--C config_file] [pipeline options]"
    echo ""
    echo "Singularity options:"
    echo "  --bind <paths>    Bind paths (default: auto-detect from config)"
    echo ""
echo "Pipeline options:"
echo "  -C <config>     Path to config file"
echo "  -c             Run Clumping + Thresholding (C+T)"
echo "  -l             Run LDpred2"
echo "  -s             Run lassosum2"
echo "  -P             Run PRSice2 (requires -c)"
echo "  -S             Skip summary stats alignment"
echo "  -B             Binary phenotype"
echo "  -x             Run PRS-CSx (joint-ancestry)"
echo "  -v             Run VIPRS"
echo "  -E             Run PROSPER (joint-ancestry)"
    echo ""
    echo "Examples:"
    echo "  # On SLURM HPC"
    echo "  sbatch $0 --C config.txt -c -P"
    echo ""
    echo "  # Local machine"
    echo "  $0 --C config.txt -c -l -s"
    exit 1
}

is_slurm() {
    [[ -n "${SLURM_JOB_ID:-}" ]]
}

run_in_container() {
    local binds="$1"
    shift
    
    singularity exec \
        ${binds:+--bind "$binds"} \
        --bind "/tmp:/tmp" \
        --pwd "${path_repo}" \
        "${path_repo}/prsv2_latest.sif" \
        "$@"
}

auto_bind() {
    local binds=""
    
    if [[ -f "${CONFIG_FILE:-}" ]]; then
        while IFS= read -r line; do
            case "$line" in
                summary_stats_file=*|summary_stats_files=*|multi_pheno_file=*|phenotype_info_file=*|bim_file_path=*|study_sample=*|study_sample_anc2=*|output_path=*|path_repo=*|gwas_pca_eigenvec_file=*|afreq_file=*|ld_cache_dir=*|ld_matrix_dir=*|path_code=*|path_ref_dir=*|target_sumstats_file=*|training_sumstats_file=*|reference_SNPS_bim=*|bfile_gwas_input=*|bfile_study_sample=*|covariate_file_gwas=*|covariate_file_study_sample=*|viprs_ref_glob=*|provided_sumstats=*|prosper_package=*|prosper_training_sumstats=*|prosper_target_sumstats=*)
                    local path="${line#*=}"
                    path="${path%\"}"
                    path="${path#\"}"
                    
                    if [[ "$path" == /* ]]; then
                        # Get the top-level directory (e.g., /scratch.global)
                        local root_dir="/$(echo "$path" | cut -d'/' -f2)"
                        
                        # CRITICAL: Only add if the directory exists on the host MSI machine
                        if [[ -d "$root_dir" ]]; then
                            if [[ ! "$binds" =~ "$root_dir" ]]; then
                                binds="${binds:+${binds},}${root_dir}"
                            fi
                        else
                            # Optional: warn the user if their config points to a ghost path
                            echo "Note: Config references $root_dir, but it doesn't exist on this system. Skipping bind." >&2
                        fi
                    fi
                    ;;
            esac
        done < "${CONFIG_FILE}"
    fi
    echo "$binds"
}

PIPELINE_ARGS=""
BIND_PATHS=""

# Parse own args first to find config
while [[ $# -gt 0 ]]; do
    case "$1" in
        --bind) 
            BIND_PATHS="$2"; shift 2 ;;
        --C|-C) 
            CONFIG_FILE=$(realpath "$2"); 
            source ${CONFIG_FILE}
            PIPELINE_ARGS+="-C ${CONFIG_FILE} "
            shift 2 ;;
        --) 
            shift; PIPELINE_ARGS+="$* "; break ;;
        -*) 
            PIPELINE_ARGS+="$1 "; shift ;;
        *) 
            PIPELINE_ARGS+="$1"; shift ;;
    esac
done


# Build bind paths only from existing directories
DETECTED_BINDS="$(auto_bind)"
FINAL_BINDS="${BIND_PATHS:-$DETECTED_BINDS}"

# --- PROSPER: submit as parallel SLURM job (avoids nested singularity) ---
PROSPER_JOB_ID=""
if [[ "${RUN_PROSPER:-false}" == true ]]; then
    # Defaults for PROSPER variables not typically in the config file
    prosper_package="${prosper_package:-/projects/standard/gdc/public/prs_methods/scripts/PROSPER}"
    prosper_tuning_fraction="${prosper_tuning_fraction:-0.7}"
    prosper_split_seed="${prosper_split_seed:-42}"
    prosper_ncores="${prosper_ncores:-5}"
    _prosper_sif="${path_repo}/singleprshelper_latest.sif"
    _main_sif="${path_repo}/prsv2_latest.sif"

    # Extract plink2 (static binary) from prsv2_latest.sif to a host-accessible path
    _plink2_host_dir="${output_path}/.prosper_tools"
    _plink2_host="${_plink2_host_dir}/plink2"
    if [[ ! -x "${_plink2_host}" ]]; then
        mkdir -p "${_plink2_host_dir}"
        singularity exec "${_main_sif}" bash -c "cp /opt/conda/envs/multiPRS/bin/plink2 /dev/stdout" \
            > "${_plink2_host}" 2>/dev/null
        chmod +x "${_plink2_host}"
    fi
    if [[ -x "${_plink2_host}" ]]; then
        _prosper_binds="--bind ${_plink2_host_dir}:/usr/local/bin"
        _plink2_path="/usr/local/bin/plink2"
    else
        _prosper_binds=""
        _plink2_path="plink2"
        echo "WARNING: Failed to extract plink2 from ${_main_sif} — PROSPER may fail."
    fi

    PROSPER_DIR="${output_path}/prs_pipeline/PROSPER/temp"
    mkdir -p "${PROSPER_DIR}"
    PROSPER_CONFIG="${PROSPER_DIR}/PROSPER_temp_config.txt"
    cat <<PEOF > "${PROSPER_CONFIG}"
prosper_package=${prosper_package}
study_sample=${study_sample}
summary_stats_file=${summary_stats_file}
prosper_training_sumstats=${prosper_training_sumstats}
prosper_target_sumstats=${prosper_target_sumstats:-}
prosper_training_anc=${prosper_training_anc}
prosper_target_anc=${prosper_target_anc}
study_sample_anc2=${study_sample_anc2}
prosper_tuning_fraction=${prosper_tuning_fraction}
prosper_split_seed=${prosper_split_seed}
prosper_ncores=${prosper_ncores}
output_path=${output_path}
path_plink2=${_plink2_path}
phenotype_info_file=${phenotype_info_file:-}
PEOF

    if is_slurm; then
        _prosper_wrap="singularity exec --bind /projects:/projects --bind /scratch.global:/scratch.global --bind /tmp:/tmp ${_prosper_binds} --pwd ${path_repo} ${_prosper_sif} bash ${path_repo}/src/run_PROSPER.sh --c ${PROSPER_CONFIG}"
        PROSPER_JOB_ID=$(sbatch --parsable \
            --time=6:00:00 \
            --cpus-per-task="${prosper_ncores}" \
            --mem=32g \
            --job-name=PROSPER \
            -o "${output_path}/prs_pipeline/PROSPER/prosper_%j.out" \
            --wrap="${_prosper_wrap}")
        echo "[$(date)] PROSPER submitted as parallel SLURM job ${PROSPER_JOB_ID}"
    else
        echo "[$(date)] PROSPER requested but not on SLURM — running synchronously."
        singularity exec \
            --bind "/projects:/projects" \
            --bind "/scratch.global:/scratch.global" \
            --bind "/tmp:/tmp" \
            ${_prosper_binds} \
            --pwd "${path_repo}" \
            "${_prosper_sif}" \
            bash "${path_repo}/src/run_PROSPER.sh" --c "${PROSPER_CONFIG}"
        echo "[$(date)] PROSPER complete."
    fi
fi

# Execute main pipeline
run_in_container "${FINAL_BINDS}" \
    bash "${path_repo}/run_single_ancestry_PRS_pipeline.sh" ${PIPELINE_ARGS}

# --- Wait for PROSPER job if it was submitted in parallel ---
if [[ -n "${PROSPER_JOB_ID}" ]]; then
    echo "[$(date)] Waiting for PROSPER job ${PROSPER_JOB_ID} to complete..."
    while squeue -j "$PROSPER_JOB_ID" -h -o "%T" 2>/dev/null | grep -qE "PENDING|RUNNING|CONFIGURING|COMPLETING"; do
        sleep 10
    done
    prosper_exit=$(sacct -j "$PROSPER_JOB_ID" --format=ExitCode -n -P 2>/dev/null | head -1)
    echo "[$(date)] PROSPER job ${PROSPER_JOB_ID} finished (exit code: ${prosper_exit})."

    # Re-evaluate PROSPER on test data (main pipeline ran before PROSPER completed)
    if [[ "${prosper_exit}" == "0:0" && -n "${test_sample:-}" ]]; then
        echo "[$(date)] Re-evaluating PROSPER on test data..."
        _methods_output="${output_path}/prs_pipeline"
        _ss_local="${summary_stats_file}"
        run_in_container "${FINAL_BINDS}" \
            bash "${path_repo}/src/score_test.sh" \
                --test-bfile "${test_sample}" \
                --train-out-dir "${_methods_output}" \
                --pheno-file "${phenotype_info_file:-}" \
                --test-pca-file "${gwas_pca_eigenvec_file:-}" \
                --sumstats "${_ss_local}" \
                --path-repo "${path_repo}" \
                --binary-flag "${binary_flag:-F}" \
                --ran-ct false \
                --ran-ldpred2 false \
                --ran-lassosum2 false \
                --ran-prsice2 false \
                --ran-prscsx false \
                --ran-viprs false \
                --ran-prosper true
        echo "[$(date)] PROSPER re-evaluation complete."
    fi
fi
