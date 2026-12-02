#!/bin/bash
#SBATCH --job-name=dairc_tractor_snpherit_chr1_100Mb
#SBATCH --output=dairc_tractor_snpherit_chr1_100Mb_%j.log
#SBATCH --mem=32G
#SBATCH --time=72:00:00

set -euo pipefail

module use "/users/4/coffm049/software/GDCGenomicsQC/envs"
module load gdcgenomicsMSI

command -v gdcgenomicsqc >/dev/null || { echo "gdcgenomicsqc is not loaded" >&2; exit 1; }

OUT_DIR="/projects/regulated/saonli_abcd/shared/coffm049/abcd_imputed"
RFMIX_DIR="$OUT_DIR/02-localAncestry"
TRACTOR_VCF="$RFMIX_DIR/chr1.100Mb.phased.vcf.gz"
TRACTOR_MSP="$RFMIX_DIR/chr1.lai.msp.tsv"
PHENO="/projects/regulated/cdni-nih-bdc/shared/data/ABCD/7.0_ABCD_tabulated_data/Imaging/mr_y_smri__vol__aseg.tsv"
BED_PREFIX="f1.b38_1"
BED="$OUT_DIR/full/$BED_PREFIX.bed"
BIM="$OUT_DIR/full/$BED_PREFIX.bim"
FAM="$OUT_DIR/full/$BED_PREFIX.fam"
PGEN="$OUT_DIR/full/$BED_PREFIX.pgen"
PVAR="$OUT_DIR/full/$BED_PREFIX.pvar"
LIFTED_PVAR="$OUT_DIR/full/$BED_PREFIX.lifted.pvar"
PSAM="$OUT_DIR/full/$BED_PREFIX.psam"
CONFIGFILE="/users/4/coffm049/software/GDCGenomicsQC/config/msiABCD_dairc_tractor_snpHerit_chr1_100Mb.yaml"

[ -s "$PHENO" ] || { echo "Missing phenotype file: $PHENO" >&2; exit 1; }
[ -s "$CONFIGFILE" ] || { echo "Missing config file: $CONFIGFILE" >&2; exit 1; }
grep -Eq '^[[:space:]]*num_ancestries:[[:space:]]*5[[:space:]]*$' "$CONFIGFILE" || { echo "Expected tractor.num_ancestries: 5 in $CONFIGFILE" >&2; exit 1; }
grep -Eq '^[[:space:]]*run_classic:[[:space:]]*true[[:space:]]*$' "$CONFIGFILE" || { echo "Expected tractor.run_classic: true in $CONFIGFILE" >&2; exit 1; }
grep -Eq '^[[:space:]]*classic_sample_set:[[:space:]]*.*unrelated' "$CONFIGFILE" || { echo "Expected tractor.classic_sample_set: unrelated in $CONFIGFILE" >&2; exit 1; }
grep -Eq '^[[:space:]]*run_mix:[[:space:]]*false[[:space:]]*$' "$CONFIGFILE" || { echo "Expected tractor.run_mix: false for this standard TRACTOR run in $CONFIGFILE" >&2; exit 1; }
grep -Eq '^[[:space:]]*method:[[:space:]]*"AdjHE-RE"[[:space:]]*$' "$CONFIGFILE" || { echo "Expected snpHerit.method: AdjHE-RE in $CONFIGFILE" >&2; exit 1; }
grep -Eq '^[[:space:]]*npc:[[:space:]]*10[[:space:]]*$' "$CONFIGFILE" || { echo "Expected snpHerit.npc: 10 in $CONFIGFILE" >&2; exit 1; }
# TRACTOR_VCF is produced by make100MbPhasedVcf; TRACTOR_MSP by estimateLocalAncestryPerChromosome.

if [ ! -s "$BED" ] || [ ! -s "$BIM" ] || [ ! -s "$FAM" ]; then
    [ -s "$PGEN" ] || { echo "Missing genotype backbone: $PGEN" >&2; exit 1; }
    [ -s "$LIFTED_PVAR" ] || { echo "Missing genotype backbone: $LIFTED_PVAR" >&2; exit 1; }
    [ -s "$PSAM" ] || { echo "Missing genotype backbone: $PSAM" >&2; exit 1; }
    if [ ! -e "$PVAR" ] && [ ! -L "$PVAR" ]; then
        ln -s "$(basename "$LIFTED_PVAR")" "$PVAR"
    fi
fi

# One shot: QC outputs, local ancestry (LAI), classic TRACTOR, and SNP heritability.
gdcgenomicsqc run_gwas run_snpHerit \
  --configfile "$CONFIGFILE" --rerun-incomplete --forceall
