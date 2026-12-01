#!/bin/bash -l
# Snakemake's adapter may pass `-u` to this child shell. Clear it explicitly:
# MSI's Conda activation script references optional variables before defining them.
set +u
set -eo pipefail

#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=30GB
#SBATCH --time=5:00:00
#SBATCH -p msismall
#SBATCH -o PRScsx.out
#SBATCH --job-name PRScsx


load_config() {
    local file_path="$1"
    if [[ -f "$file_path" ]]; then
        echo "Loading configuration from: $file_path"
        # Source the file. Variables set in the config will override defaults.
        # Note: 'source' is used for shell-readable KEY="VALUE" files.
        source "$file_path"
        return 0
    else
        echo "ERROR: Configuration file not found at $file_path" >&2
        return 1
    fi
}

usage() {
  cat <<EOF
Usage: $0 \
  --c PATH \
  --path_code PATH \
  --path_data_root PATH \
  --path_ref_dir PATH \
  --path_plink2 PATH \
  --anc1 STR \
  --anc2 STR \
  --target_sumstats_file PATH \
  --training_sumstats_file PATH \
  --target_testing_keep_file PATH \
  --target_testing_pheno_file PATH \
  --training_study_pheno_file PATH \
  --output_dir PATH \
  --reference_SNPS_bim PATH \
  --study_sample_plink PATH \
  --study_sample_plink_anc2 PATH

Defaults are shown in the header but script will fail if any are incorrect.
EOF
}

# ---- Defaults (documented only; must be overridden or validated) ----
path_code="/projects/standard/gdc/public/prs_methods/scripts/PRScsx"
path_data_root="/projects/standard/gdc/public/prs_methods/data/simulated_1000G"
path_ref_dir="/projects/standard/gdc/public/prs_methods/ref/ref_PRScsx/1kg_ref"
path_plink2="/projects/standard/gdc/public/plink2"
anc1="AFR"
anc2="EUR"
target_sumstats_file="${path_data_root}/gwas/target_sumstats.txt"
training_sumstats_file="${path_data_root}/gwas/training_sumstats.txt"
target_study_pheno_file="${path_data_root}/metadata/${anc1}_study.pheno"
target_testing_keep_file="${path_data_root}/metadata/${anc1}_testing.keep"
target_testing_pheno_file="${path_data_root}/metadata/${anc1}_testing.pheno"
training_study_pheno_file="${path_data_root}/metadata/${anc2}_study.pheno"
output_dir="${path_data_root}"
reference_SNPS_bim="${path_data_root}/anc1_plink_files/${anc1}_simulation_study_sample"
study_sample_plink="${path_data_root}/anc1_plink_files/${anc1}_simulation_study_sample"
study_sample_plink_anc2="${path_data_root}/anc2_plink_files/${anc2}_simulation_study_sample"
prs_pipeline="/projects/standard/gdc/public/prs_methods/scripts/prs_pipeline"

# ---- Parse args ----
while [[ $# -gt 0 ]]; do
  case "$1" in
    --c) config_file="$2"; shift 2; break ;;
    --path_code) path_code="$2"; shift 2;;
    --prs_pipeline) prs_pipeline="$2"; shift 2;;
    --path_data_root) path_data_root="$2"; shift 2;;
    --path_ref_dir) path_ref_dir="$2"; shift 2;;
    --path_plink2) path_plink2="$2"; shift 2;;
    --anc1) anc1="$2"; shift 2;;
    --anc2) anc2="$2"; shift 2;;
    --target_sumstats_file) target_sumstats_file="$2"; shift 2;;
    --training_sumstats_file) training_sumstats_file="$2"; shift 2;;
    --target_study_pheno_file) target_study_pheno_file="$2"; shift 2;;
    --target_testing_keep_file) target_testing_keep_file="$2"; shift 2;;
    --target_testing_pheno_file) target_testing_pheno_file="$2"; shift 2;;
    --training_study_pheno_file) training_study_pheno_file="$2"; shift 2;;
    --output_dir) output_dir="$2"; shift 2;;
    --reference_SNPS_bim) reference_SNPS_bim="$2"; shift 2;;
    --study_sample_plink) study_sample_plink="$2"; shift 2;;
    --study_sample_plink_anc2) study_sample_plink_anc2="$2"; shift 2;;
    -h|--help) usage; exit 0;;
    *) echo "Unknown option: $1"; usage; exit 1;;
  esac
done

if [[ -n "$config_file" ]]; then
    # Case 1: --config was specified. Load it, and it overrides ALL defaults.
    load_config "$config_file" || exit 1
else
    # Case 2: No --config was specified.
    # The variables set by the individual flags in step 3 are used.
    echo "No --c file specified. Using command-line arguments and defaults."
fi

# ---- Validate required args ----
required_vars=(path_code path_data_root path_ref_dir path_plink2 anc1 anc2 \
  target_sumstats_file training_sumstats_file output_dir reference_SNPS_bim \
  study_sample_plink study_sample_plink_anc2 target_study_pheno_file \
  target_testing_keep_file target_testing_pheno_file training_study_pheno_file)

for v in "${required_vars[@]}"; do
  if [[ -z "${!v:-}" ]]; then
    echo "ERROR: --$v is required"; usage; exit 1
  fi
done

paths_to_check=(target_sumstats_file training_sumstats_file target_testing_keep_file target_testing_pheno_file training_study_pheno_file)
for input_file in "${target_sumstats_file}" "${training_sumstats_file}" "${target_testing_keep_file}" "${target_testing_pheno_file}" "${training_study_pheno_file}"; do
  if [[ ! -f "${input_file}" ]]; then
    echo "ERROR: required input does not exist: ${input_file}"; usage; exit 1
  fi
done

# ---- Load environment ----
source /projects/standard/gdc/public/envs/load_miniconda3.sh

# ---- Derived variables ----
target_sst_file_using="${path_data_root}/gwas/target_sumstats_PRScsx.txt"
training_sst_file_using="${path_data_root}/gwas/training_sumstats_PRScsx.txt"

awk 'BEGIN {OFS="\t"} NR==1 {print "SNP","A1","A2","BETA","SE"} NR>1 {print $1,$3,$4,$5,$6}' \
  "${target_sumstats_file}" > "${target_sst_file_using}"

GWAS_sample_size_target=$(awk 'NR==2 {print $NF}' "${target_sumstats_file}")

awk 'BEGIN {OFS="\t"} NR==1 {print "SNP","A1","A2","BETA","SE"} NR>1 {print $1,$3,$4,$5,$6}' \
  "${training_sumstats_file}" > "${training_sst_file_using}"

GWAS_sample_size_training=$(awk 'NR==2 {print $NF}' "${training_sumstats_file}")

final_output_dir=${output_dir}/prs_pipeline/PRScsx
mkdir -p "${final_output_dir}"

# PRS-CSx's 1KG-HM3 reference uses rsIDs, while the simulated data use
# chr:position:ref:alt IDs. Positions are on the same build, so create a
# method-specific BIM and summary statistics with reference rsIDs. The mapping
# is reversed again for PLINK scoring against the original study samples.
reference_snpinfo="${path_ref_dir}/snpinfo_mult_1kg_hm3"
[[ -f "${reference_snpinfo}" ]] || {
  echo "Missing PRS-CSx reference metadata: ${reference_snpinfo}" >&2
  exit 1
}

make_prscsx_bim_and_id_map() {
  local source_prefix="$1"
  local label="$2"
  local prscsx_prefix="${final_output_dir}/PRScsx_${label}_reference"
  local id_map="${final_output_dir}/PRScsx_${label}_rsid_to_original.tsv"

  awk '
    NR == FNR {
      if (FNR > 1) ref[$1 SUBSEP $3] = $2
      next
    }
    {
      key = $1 SUBSEP $4
      if (key in ref) $2 = ref[key]
      print
    }
  ' "${reference_snpinfo}" "${source_prefix}.bim" > "${prscsx_prefix}.bim"

  awk '
    NR == FNR {
      if (FNR > 1) ref[$1 SUBSEP $3] = $2
      next
    }
    {
      key = $1 SUBSEP $4
      if (key in ref) print ref[key] "\t" $2
    }
  ' "${reference_snpinfo}" "${source_prefix}.bim" > "${id_map}"

  local n_mapped
  n_mapped=$(wc -l < "${id_map}")
  if [[ "${n_mapped}" -eq 0 ]]; then
    echo "No ${label} variants overlap the PRS-CSx reference by CHR:BP." >&2
    exit 1
  fi
  echo "Mapped ${n_mapped} ${label} variants to PRS-CSx rsIDs."
}

make_prscsx_sumstats() {
  local source_file="$1"
  local output_file="$2"
  local label="$3"

  awk '
    NR == FNR {
      if (FNR > 1) ref[$1 SUBSEP $3] = $2
      next
    }
    FNR == 1 { print; next }
    {
      split($1, id, ":")
      chrom = id[1]
      sub(/^chr/, "", chrom)
      key = chrom SUBSEP id[2]
      if (key in ref) {
        $1 = ref[key]
        print
        n++
      }
    }
    END {
      if (n == 0) {
        print "No " label " summary-statistic variants overlap the PRS-CSx reference by CHR:BP." > "/dev/stderr"
        exit 1
      }
    }
  ' label="${label}" "${reference_snpinfo}" "${source_file}" > "${output_file}"

  echo "Mapped $(($(wc -l < "${output_file}") - 1)) ${label} summary-statistic variants to PRS-CSx rsIDs."
}

restore_original_ids_for_scoring() {
  local source_weights="$1"
  local id_map="$2"
  local scoring_weights="$3"

  awk '
    NR == FNR { original_id[$1] = $2; next }
    NR == 1 { print; next }
    $2 in original_id {
      $2 = original_id[$2]
      print
    }
  ' "${id_map}" "${source_weights}" > "${scoring_weights}"

  if [[ $(($(wc -l < "${scoring_weights}") - 1)) -eq 0 ]]; then
    echo "No PRS-CSx weights could be mapped back to study-sample IDs: ${source_weights}" >&2
    exit 1
  fi
}

make_prscsx_bim_and_id_map "${reference_SNPS_bim}" "${anc1}"
make_prscsx_bim_and_id_map "${study_sample_plink_anc2}" "${anc2}"

prscsx_bim_prefix="${final_output_dir}/PRScsx_${anc1}_reference"
target_sst_file_prscsx="${final_output_dir}/target_sumstats_PRScsx_hm3.txt"
training_sst_file_prscsx="${final_output_dir}/training_sumstats_PRScsx_hm3.txt"
make_prscsx_sumstats "${target_sst_file_using}" "${target_sst_file_prscsx}" "${anc1}"
make_prscsx_sumstats "${training_sst_file_using}" "${training_sst_file_prscsx}" "${anc2}"

out_prefix_anc1="PRScsx_${anc1}_pst_eff_a1_b0.5_phiauto"
out_prefix_anc2="PRScsx_${anc2}_pst_eff_a1_b0.5_phiauto"
missing_chromosomes=()
for chrom in {1..22}; do
  if [[ ! -s "${final_output_dir}/${out_prefix_anc1}_chr${chrom}.txt" ||
        ! -s "${final_output_dir}/${out_prefix_anc2}_chr${chrom}.txt" ]]; then
    missing_chromosomes+=("${chrom}")
  fi
done

if (( ${#missing_chromosomes[@]} > 0 )); then
  missing_chromosomes_csv=$(IFS=,; echo "${missing_chromosomes[*]}")
  echo "Running PRS-CSx for missing chromosomes: ${missing_chromosomes_csv}"
  echo "Python call:"
  echo "python ${path_code}/PRScsx.py --ref_dir=${path_ref_dir} \
    --bim_prefix=${prscsx_bim_prefix} \
    --sst_file=${training_sst_file_prscsx},${target_sst_file_prscsx} \
    --n_gwas=${GWAS_sample_size_training},${GWAS_sample_size_target} \
    --pop=${anc2},${anc1} \
    --out_dir=${final_output_dir} \
    --out_name=PRScsx_joint_${anc1} \
    --chrom=${missing_chromosomes_csv} \
    --seed=42"

  python "${path_code}/PRScsx.py" --ref_dir="${path_ref_dir}" \
    --bim_prefix="${prscsx_bim_prefix}" \
    --sst_file="${training_sst_file_prscsx},${target_sst_file_prscsx}" \
    --n_gwas="${GWAS_sample_size_training},${GWAS_sample_size_target}" \
    --pop="${anc2},${anc1}" \
    --out_dir="${final_output_dir}" \
    --out_name=PRScsx \
    --chrom="${missing_chromosomes_csv}" \
    --seed=42
else
  echo "All PRS-CSx chromosome outputs are already present; proceeding to scoring."
fi

pushd "${final_output_dir}"
  combined_file_anc1="PRScsx_${anc1}_combined_weights.txt"

  echo -e "CHR\tSNP\tBP\tA1\tA2\tBETA" > "$combined_file_anc1"
  for chr in {1..22}; do
    awk -v OFS="\t" '{print $1, $2, $3, $4, $5, $6}' ${out_prefix_anc1}_chr${chr}.txt >> "$combined_file_anc1"
  done

  combined_file_anc2="PRScsx_${anc2}_combined_weights.txt"

  echo -e "CHR\tSNP\tBP\tA1\tA2\tBETA" > "$combined_file_anc2"
  for chr in {1..22}; do
    awk -v OFS="\t" '{print $1, $2, $3, $4, $5, $6}' ${out_prefix_anc2}_chr${chr}.txt >> "$combined_file_anc2"
  done

  score_file_anc1="PRScsx_${anc1}_score_weights.txt"
  restore_original_ids_for_scoring "$combined_file_anc1" \
    "${final_output_dir}/PRScsx_${anc1}_rsid_to_original.tsv" "$score_file_anc1"
  "${path_plink2}" --bfile "${study_sample_plink}" \
    --keep "${target_testing_keep_file}" \
    --score "$score_file_anc1" 2 4 6 header \
    --out PRScsx_joint_${anc1}_score

  Rscript ${prs_pipeline}/src/PRS_sscore_to_R2.R \
    --score PRScsx_joint_${anc1}_score.sscore \
    --pheno "${target_testing_pheno_file}" --out .
  mv PRS_sscore_R_sqr.txt ${anc1}_PRS_sscore_Rsqr.txt
  mv adj_PRS_sscore_Rsqr.txt ${anc1}_adj_PRS_sscore_Rsqr.txt
  mv PRS_sscore_metrics.tsv ${anc1}_PRS_sscore_metrics.tsv

  score_file_anc2="PRScsx_${anc2}_score_weights.txt"
  restore_original_ids_for_scoring "$combined_file_anc2" \
    "${final_output_dir}/PRScsx_${anc2}_rsid_to_original.tsv" "$score_file_anc2"
  "${path_plink2}" --bfile "${study_sample_plink_anc2}" --score "$score_file_anc2" 2 4 6 header --out PRScsx_joint_${anc2}_score

  Rscript ${prs_pipeline}/src/PRS_sscore_to_R2.R \
    --score PRScsx_joint_${anc2}_score.sscore \
    --pheno "${training_study_pheno_file}" --out .
  mv PRS_sscore_R_sqr.txt ${anc2}_PRS_sscore_Rsqr.txt
  mv adj_PRS_sscore_Rsqr.txt ${anc2}_adj_PRS_sscore_Rsqr.txt
  mv PRS_sscore_metrics.tsv ${anc2}_PRS_sscore_metrics.tsv
popd
