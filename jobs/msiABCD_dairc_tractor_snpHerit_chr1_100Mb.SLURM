#!/bin/bash
#SBATCH --job-name=dairc_tractor_snpherit_chr1_100Mb
#SBATCH --output=dairc_tractor_snpherit_chr1_100Mb_%j.log
#SBATCH --mem=1G
#SBATCH --time=72:00:00

module use "/users/4/coffm049/software/GDCGenomicsQC/envs"
module load gdcgenomicsMSI

# One shot: QC -> phasing/RFMix -> classic TRACTOR GWAS -> SNP heritability.
# OUT_DIR, chromosomes, phenotype, covariates and methods all live in the config.
# gdcgenomicsqc adds --profile hpc, --snakefile and --rerun-incomplete; the
# profile submits the per-rule jobs to SLURM, so this master needs no big memory.
gdcgenomicsqc --until run_gwas run_snpHerit \
  --configfile "/users/4/coffm049/software/GDCGenomicsQC/config/msiABCD_dairc_tractor_snpHerit_chr1_100Mb.yaml"
