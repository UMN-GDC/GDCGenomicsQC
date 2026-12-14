#!/usr/bin/env bash
# Prepare PRS inputs from external genotypes + summary statistics.
# Produces exactly the layout prepare_prs_inputs.sh (simulation mode) produces,
# so all downstream PRS method rules are unchanged. No GWAS is run and no
# samples are split: the full target genotype set is the study sample.
set -euo pipefail

usage() {
  cat <<'USAGE'
Usage:
  prepare_external_prs_inputs.sh --out-dir DIR --anc1 AFR --anc2 EUR \
    --target-bed PREFIX --target-sumstats FILE [--target-pheno FILE] \
    [--anc2-bed PREFIX] [--training-sumstats FILE] [--training-pheno FILE] \
    [--target-bim FILE] [--target-fam FILE] [--anc2-bim FILE] [--anc2-fam FILE]
BED inputs are prefixes (extension optional; .bed stripped). Sumstats must
have a header containing SNP, CHR|CHROM, A1|ALT, A2|REF, BETA|beta,
SE|beta_se, P|pval, N (case-insensitive). Single-ancestry mode only:
omit --training-sumstats and it defaults to the target stats (multi-ancestry
rules then score target==training; format_single output is unaffected).
USAGE
}

OUT_DIR="" ANC1="AFR" ANC2="EUR"
TARGET_BED="" TARGET_BIM="" TARGET_FAM="" TARGET_SS="" TARGET_PHENO=""
ANC2_BED="" ANC2_BIM="" ANC2_FAM="" TRAINING_SS="" TRAINING_PHENO=""

while [[ $# -gt 0 ]]; do
  case "$1" in
    --out-dir) [[ $# -ge 2 ]] || { echo "Missing value for $1" >&2; exit 2; }; OUT_DIR="$2"; shift 2 ;;
    --anc1) ANC1="${2:?}"; shift 2 ;;
    --anc2) ANC2="${2:?}"; shift 2 ;;
    --target-bed) TARGET_BED="${2:?}"; shift 2 ;;
    --target-bim) TARGET_BIM="${2:?}"; shift 2 ;;
    --target-fam) TARGET_FAM="${2:?}"; shift 2 ;;
    --target-sumstats) TARGET_SS="${2:?}"; shift 2 ;;
    --target-pheno) TARGET_PHENO="${2:?}"; shift 2 ;;
    --anc2-bed) ANC2_BED="${2:?}"; shift 2 ;;
    --anc2-bim) ANC2_BIM="${2:?}"; shift 2 ;;
    --anc2-fam) ANC2_FAM="${2:?}"; shift 2 ;;
    --training-sumstats) TRAINING_SS="${2:?}"; shift 2 ;;
    --training-pheno) TRAINING_PHENO="${2:?}"; shift 2 ;;
    -h|--help) usage; exit 0 ;;
    *) echo "Unknown argument: $1" >&2; usage >&2; exit 2 ;;
  esac
done

[[ -n "$OUT_DIR" && -n "$TARGET_BED" && -n "$TARGET_SS" ]] || { echo "Error: --out-dir, --target-bed and --target-sumstats are required" >&2; usage >&2; exit 2; }
ANC2_BED="${ANC2_BED:-$TARGET_BED}"
if [[ -z "$TRAINING_SS" ]]; then
  echo "WARNING: no --training-sumstats given; training stats default to target stats (single-ancestry use only)" >&2
  TRAINING_SS="$TARGET_SS"
fi

strip_bed() { echo "${1%.bed}"; }
resolve_trio() { # prefix bim_override fam_override
  local prefix="$1" bim="${2:-}" fam="${3:-}"
  bim="${bim:-${prefix}.bim}"; fam="${fam:-${prefix}.fam}"
  for f in "${prefix}.bed" "$bim" "$fam"; do
    [[ -f "$f" ]] || { echo "Missing genotype file: $f" >&2; exit 1; }
  done
  echo "$bim $fam"
}
TARGET_BED="$(strip_bed "$TARGET_BED")"; ANC2_BED="$(strip_bed "$ANC2_BED")"
read -r TARGET_BIM TARGET_FAM <<< "$(resolve_trio "$TARGET_BED" "$TARGET_BIM" "$TARGET_FAM")"
read -r ANC2_BIM ANC2_FAM <<< "$(resolve_trio "$ANC2_BED" "$ANC2_BIM" "$ANC2_FAM")"
[[ -f "$TARGET_SS" ]] || { echo "Missing target summary statistics: $TARGET_SS" >&2; exit 1; }
[[ -f "$TRAINING_SS" ]] || { echo "Missing training summary statistics: $TRAINING_SS" >&2; exit 1; }

mkdir -p "$OUT_DIR"/{gwas,anc1_plink_files,anc2_plink_files,metadata,logs,tmp}

stage_genotypes() { # bed bim fam out_prefix
  cp "$1.bed" "$4.bed"; cp "$2" "$4.bim"; cp "$3" "$4.fam"
}

normalize_sumstats() { # in out
  awk -v src="$1" '
    function col(names,   n,i) { n = split(names, a, ","); for (i=1;i<=n;i++) if (a[i] in h) return h[a[i]]; return 0 }
    BEGIN { OFS = "\t" }
    NR == 1 {
      for (i = 1; i <= NF; i++) h[tolower($i)] = i
      snp = col("snp,rsid,id"); chr = col("chr,chrom,#chrom")
      a1 = col("a1,alt,effect_allele"); a2 = col("a2,ref,other_allele")
      beta = col("beta,b"); se = col("se,beta_se"); p = col("p,pval,p_value"); n = col("n,n_total,obs_ct")
      if (!snp || !chr || !a1 || !a2 || !beta || !se || !p) {
        printf "ERROR: summary statistics %s missing required columns (need SNP, CHR, A1, A2, BETA, SE, P; optional N)\n", src > "/dev/stderr"; exit 1
      }
      print "SNP", "CHR", "A1", "A2", "BETA", "SE", "P", "N"
      next
    }
    { print $snp, $chr, $a1, $a2, $beta, $se, $p, (n ? $n : "NA") }
  ' "$1" > "$2"
}

format_single() { # prscsx-style in, singlePRS out (positional, mirrors prepare_prs_inputs.sh)
  awk 'BEGIN {OFS="\t"} NR == 1 {print "rsid", "CHR", "A1", "A2", "beta", "beta_se", "p", "N"; next} {print $1, $2, $3, $4, $5, $6, $7, $8}' "$1" > "$2"
}

make_pheno() { # fam pheno_or_empty out
  if [[ -n "${2:-}" && -f "$2" ]]; then
    cp "$2" "$3"
  else
    awk 'BEGIN {print "FID\tIID\tPHENO"} NF >= 6 {print $1, $2, $6}' OFS="\t" "$1" > "$3"
  fi
}

stage_genotypes "$TARGET_BED" "$TARGET_BIM" "$TARGET_FAM" "$OUT_DIR/anc1_plink_files/${ANC1}_simulation_study_sample"
stage_genotypes "$ANC2_BED" "$ANC2_BIM" "$ANC2_FAM" "$OUT_DIR/anc2_plink_files/${ANC2}_simulation_study_sample"

make_pheno "$TARGET_FAM" "$TARGET_PHENO" "$OUT_DIR/metadata/${ANC1}_study.pheno"
make_pheno "$ANC2_FAM" "${TRAINING_PHENO:-$TARGET_PHENO}" "$OUT_DIR/metadata/${ANC2}_study.pheno"
# Compatibility outputs (GWAS-side files; external mode runs no GWAS).
cp "$OUT_DIR/metadata/${ANC1}_study.pheno" "$OUT_DIR/metadata/${ANC1}_gwas.pheno"
cp "$OUT_DIR/metadata/${ANC2}_study.pheno" "$OUT_DIR/metadata/${ANC2}_gwas.pheno"

normalize_sumstats "$TARGET_SS" "$OUT_DIR/gwas/target_sumstats.txt"
format_single "$OUT_DIR/gwas/target_sumstats.txt" "$OUT_DIR/gwas/target_sumstats_singlePRS.txt"
normalize_sumstats "$TRAINING_SS" "$OUT_DIR/gwas/training_sumstats.txt"
format_single "$OUT_DIR/gwas/training_sumstats.txt" "$OUT_DIR/gwas/training_single_prs_sumstats.txt"

N_TOTAL=$(awk 'NR == 2 {print $NF; exit}' "$OUT_DIR/gwas/target_sumstats.txt")
case "$N_TOTAL" in ''|*[!0-9]*) N_TOTAL=$(wc -l < "$TARGET_FAM") ;; esac

cat > "$OUT_DIR/prs_inputs.env" <<EOF
path_data_root="$OUT_DIR"
target_sumstats_file="$OUT_DIR/gwas/target_sumstats.txt"
training_sumstats_file="$OUT_DIR/gwas/training_sumstats.txt"
target_single_prs_sumstats_file="$OUT_DIR/gwas/target_sumstats_singlePRS.txt"
training_single_prs_sumstats_file="$OUT_DIR/gwas/training_single_prs_sumstats.txt"
target_gwas_pheno_file="$OUT_DIR/metadata/${ANC1}_gwas.pheno"
target_study_pheno_file="$OUT_DIR/metadata/${ANC1}_study.pheno"
training_gwas_pheno_file="$OUT_DIR/metadata/${ANC2}_gwas.pheno"
training_study_pheno_file="$OUT_DIR/metadata/${ANC2}_study.pheno"
reference_SNPS_bim="$OUT_DIR/anc1_plink_files/${ANC1}_simulation_study_sample"
study_sample_plink="$OUT_DIR/anc1_plink_files/${ANC1}_simulation_study_sample"
study_sample_plink_anc2="$OUT_DIR/anc2_plink_files/${ANC2}_simulation_study_sample"
EOF

cat > "$OUT_DIR/prs_prscsx_generated.conf" <<EOF
path_code="/projects/standard/gdc/public/prs_methods/scripts/PRScsx"
path_data_root="$OUT_DIR"
path_ref_dir="/projects/standard/gdc/public/prs_methods/ref/ref_PRScsx/1kg_ref"
path_plink2="plink2"

anc1="$ANC1"
anc2="$ANC2"

target_sumstats_file="\${path_data_root}/gwas/target_sumstats.txt"
training_sumstats_file="\${path_data_root}/gwas/training_sumstats.txt"
output_dir="/scratch.global/saonli/prs_pipeline/generated_${ANC1}_${ANC2}"

reference_SNPS_bim="\${path_data_root}/anc1_plink_files/${ANC1}_simulation_study_sample"
study_sample_plink="\${path_data_root}/anc1_plink_files/${ANC1}_simulation_study_sample"
study_sample_plink_anc2="\${path_data_root}/anc2_plink_files/${ANC2}_simulation_study_sample"

prs_pipeline="/projects/standard/gdc/public/prs_methods/scripts/prs_pipeline"
EOF

cat > "$OUT_DIR/prs_single_ancestry_${ANC1}_generated.conf" <<EOF
path_data="$OUT_DIR"
path_repo="/projects/standard/gdc/public/prs_methods/scripts/prs_pipeline"
path_plink2="plink2"

summary_stats_file="\${path_data}/gwas/target_sumstats_singlePRS.txt"
bim_file_path="\${path_data}/anc1_plink_files/${ANC1}_simulation_study_sample.bim"
study_sample="\${path_data}/anc1_plink_files/${ANC1}_simulation_study_sample"
output_path="\${path_data}/single_ancestry_${ANC1}"

n_total_gwas=$N_TOTAL
EOF

echo "External PRS inputs written under $OUT_DIR (n_total_gwas=$N_TOTAL)"
