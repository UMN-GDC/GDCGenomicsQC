#!/bin/bash
#SBATCH --job-name=dairc_tractor_chr1_100Mb
#SBATCH --output=dairc_tractor_chr1_100Mb_%j.log
#SBATCH --mem=16G
#SBATCH --time=12:00:00

set -euo pipefail

module use "/users/4/coffm049/software/GDCGenomicsQC/envs"
module load gdcgenomicsMSI

command -v bcftools >/dev/null || { echo "bcftools is not loaded" >&2; exit 1; }
command -v tabix >/dev/null || { echo "tabix is not loaded" >&2; exit 1; }
command -v gdcgenomicsqc >/dev/null || { echo "gdcgenomicsqc is not loaded" >&2; exit 1; }

RFMIX_DIR="/projects/regulated/saonli_abcd/shared/coffm049/abcd_imputed/02-localAncestry"
SOURCE_VCF="$RFMIX_DIR/chr1.phased.vcf.gz"
SOURCE_MSP="$RFMIX_DIR/chr1.lai.msp.tsv"
SUBSET_VCF="$RFMIX_DIR/chr1.100Mb.phased.vcf.gz"
SUBSET_MSP="$RFMIX_DIR/chr1.100Mb.lai.msp.tsv"

[ -s "$SOURCE_VCF" ] || { echo "Missing source VCF: $SOURCE_VCF" >&2; exit 1; }
[ -s "$SOURCE_MSP" ] || { echo "Missing source MSP: $SOURCE_MSP" >&2; exit 1; }

if bcftools view -h "$SOURCE_VCF" | grep -q '^##contig=<ID=chr1[,>]'; then
    REGION="chr1:1-100000000"
elif bcftools view -h "$SOURCE_VCF" | grep -q '^##contig=<ID=1[,>]'; then
    REGION="1:1-100000000"
else
    echo "Could not find chr1 or 1 contig in source VCF: $SOURCE_VCF" >&2
    exit 1
fi

bcftools view -r "$REGION" -Oz -o "$SUBSET_VCF" "$SOURCE_VCF"
tabix -f -p vcf "$SUBSET_VCF"

awk -F '\t' -v OFS='\t' '
    NR <= 2 { print; next }
    ($1 == "1" || $1 == "chr1") && $2 <= 100000000 {
        if ($3 > 100000000) $3 = 100000000
        print
    }
' "$SOURCE_MSP" > "$SUBSET_MSP"

[ "$(bcftools view -H "$SUBSET_VCF" | head -n 1 | wc -l)" -eq 1 ] || { echo "Empty subset VCF: $SUBSET_VCF" >&2; exit 1; }
[ "$(awk 'END { print NR }' "$SUBSET_MSP")" -gt 2 ] || { echo "Empty subset MSP: $SUBSET_MSP" >&2; exit 1; }

gdcgenomicsqc run_gwas \
  --configfile "/users/4/coffm049/software/GDCGenomicsQC/config/msiABCD_dairc_tractor_chr1_100Mb.yaml" \
  --rerun-incomplete
