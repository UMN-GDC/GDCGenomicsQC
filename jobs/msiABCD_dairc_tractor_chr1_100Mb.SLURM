#!/bin/bash
#SBATCH --job-name=dairc_tractor_chr1_100Mb
#SBATCH --output=dairc_tractor_chr1_100Mb_%j.log
#SBATCH --mem=16G
#SBATCH --time=12:00:00

set -euo pipefail

module use "/users/4/coffm049/software/GDCGenomicsQC/envs"
module load gdcgenomicsMSI

command -v gdcgenomicsqc >/dev/null || { echo "gdcgenomicsqc is not loaded" >&2; exit 1; }

OUT_DIR="/projects/regulated/saonli_abcd/shared/coffm049/abcd_imputed"
RFMIX_DIR="$OUT_DIR/02-localAncestry"
TRACTOR_VCF="$RFMIX_DIR/chr1.100Mb.phased.vcf.gz"
TRACTOR_MSP="$RFMIX_DIR/chr1.100Mb.lai.msp.tsv"
PHENO="/projects/regulated/cdni-nih-bdc/shared/data/ABCD/7.0_ABCD_tabulated_data/Imaging/mr_y_smri__vol__aseg.tsv"

[ -s "$PHENO" ] || { echo "Missing phenotype file: $PHENO" >&2; exit 1; }
[ -s "$TRACTOR_VCF" ] || { echo "Missing TRACTOR VCF: $TRACTOR_VCF" >&2; exit 1; }
[ -s "$TRACTOR_MSP" ] || { echo "Missing TRACTOR MSP: $TRACTOR_MSP" >&2; exit 1; }

if [ ! -s "$OUT_DIR/full/f1.b38.bed" ] || [ ! -s "$OUT_DIR/full/f1.b38.bim" ] || [ ! -s "$OUT_DIR/full/f1.b38.fam" ]; then
    [ -s "$OUT_DIR/full/f1.b38.pgen" ] || { echo "Missing genotype backbone: $OUT_DIR/full/f1.b38.pgen" >&2; exit 1; }
    [ -s "$OUT_DIR/full/f1.b38.pvar" ] || { echo "Missing genotype backbone: $OUT_DIR/full/f1.b38.pvar" >&2; exit 1; }
    [ -s "$OUT_DIR/full/f1.b38.psam" ] || { echo "Missing genotype backbone: $OUT_DIR/full/f1.b38.psam" >&2; exit 1; }
fi

gdcgenomicsqc run_gwas \
  --configfile "/users/4/coffm049/software/GDCGenomicsQC/config/msiABCD_dairc_tractor_chr1_100Mb.yaml" \
  --rerun-incomplete
