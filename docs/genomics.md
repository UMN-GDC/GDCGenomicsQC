# Genomics

This section outlines the standard procedures for the genomic data processing pipeline
and how to configure them via the config file.

## Standard Procedure

### Module 1: Crossmap (optional)
CrossMap converts genome coordinates and annotation files between different reference assemblies.
It supports a wide array of file formats, including BAM, CRAM, SAM, VCF, Wiggle, BigWig,
BED, GFF, and GTF. For the purposes of our pipeline we will make use of PLINK Binary
format and convert the genome build to GRCh38 (default: GRCh37 to GRCh38).

- **Config option:** `liftover: true` (Default: `true`)
- **Description:** Set to `false` if the input data is already GRCh38.

Example in `config.yaml`:

```yaml
liftover: true  # Set to false if data is already GRCh38
```

### Module 2: GenotypeHarmonizer (optional)
GenotypeHarmonizer integrates genetic data by resolving inconsistencies in genomic strand
and file format. It will align study datasets to a specified reference genome and uses
linkage disequilibrium (LD) to solve unknown or ambiguous strand issues and SNPs. We
use it in our pipeline to align sample data to the GRCh38 reference genome using the
reference file `ALL.hgdp1kg.filtered.SNV_INDEL.38.phased.shapeit5.vcf`.

- **Config option:** `harmonize: true` (Default: `true`)
- **Description:** Set to `false` if the data is already harmonized.

Example in `config.yaml`:

```yaml
harmonize: true  # Set to false if data is already harmonized
```

### Module 3: Initial QC
Performs Quality Control prior to relatedness checks.

- Exclude SNPs and individuals with >10% missingness (**Plink**; configurable via ``initial_variant_missingness`` and ``initial_subject_missingness``).
- Exclude SNPs and individuals with >2% missingness (**Plink**; configurable via ``final_variant_missingness`` and ``final_subject_missingness``).

The variant missingness filter is applied in two stages:

1. ``initial_variant_missingness`` (default: 0.1) — applied per-chromosome in the ``convertPlink`` step, before allele alignment.
2. ``final_variant_missingness`` (default: 0.02) — applied in ``initialFilter.sh`` after allele alignment, using a more stringent threshold.

Sample missingness is also filtered in two stages within ``initialFilter.sh``:

1. ``initial_subject_missingness`` (default: 0.1) — applied before the final variant missingness filter.
2. ``final_subject_missingness`` (default: 0.02) — applied after the final variant missingness filter.

All four thresholds can be overridden in ``config.yaml`` and are ``nullable`` (set to ``null`` to skip the filter).

### Module 4: Relatedness
This module uses **KING** to separate related and unrelated study samples. The module
also performs **PC-AiR** and **PC-Relate** for kinship estimation.

**KING** is a toolset that makes use of SNP data to identify how closely two individuals
are related based on their DNA. This inference is based on the **kinship coefficient** ($\phi$).

The fundamental equation KING uses to estimate the kinship coefficient $\phi$ between
individuals $i$ and $j$ is based on the counts of **Heterozygote-Heterozygote (Het-Het)**
and **Heterozygote-Homozygote (Het-Hom)** mismatches:

$$
\phi_{ij} = \frac{N_{Aa,Aa} - 2N_{AA,aa}}{N_{Aa,i} + N_{Aa,j}}
$$

Based on the calculated $\phi$, relationships are categorized as follows:

```{list-table} Relationship Inference Criteria
:widths: 30 30 40
:header-rows: 1

* - Relationship Degree
  - Kinship Coefficient ($\phi$)
  - Examples
* - **Duplicate/Twin**
  - $> 0.354$
  - Identical twins, same person sampled
* - **1st-Degree**
  - $[0.177, 0.354]$
  - Parent-Offspring, Full Siblings
* - **2nd-Degree**
  - $[0.0884, 0.177]$
  - Grandparent-Grandchild, Half-siblings
* - **Unrelated**
  - $< 0.0442$
  - No close detectable relation
```

PC-AiR is used to perform Principal Component Analysis (PCA) for population structure
detection while accounting for known or cryptic relatedness. It identifies a subset of
unrelated individuals that represent the ancestral diversity of the sample to compute
the principal components (PCs).

The method utilizes the kinship coefficients ($\phi$) calculated by **KING** to
define a "partition" of the data.

PC-Relate uses the principal components from PC-AiR to estimate kinship coefficients
and IBS (Identity By State) sharing probabilities while adjusting for population stratification.

The primary metric produced is the **PC-Relate Kinship Coefficient** ($\phi_{ij}^{PCR}$),
which is estimated using a ratio of genetic covariance adjusted for local ancestry:

$$
\phi_{ij}^{PCR} = \frac{\text{Cov}(G_i, G_j)}{2 \sqrt{\text{Var}(G_i) \text{Var}(G_j)}}
$$

Config Options:

```yaml
relatedness:
    method: "king"  # Options: "king", "primus", or other (assumes unrelated)
    cutoff: 0.0884  # Pairwise kinship cutoff for "unrelated"

SEX_CHECK: true  # Whether to perform sex check
GRM: true  # Whether to compute GRM
```

```{list-table} Relatedness Method Comparison
:widths: 20 40 40
:header-rows: 1

* - Method
  - Primary Strength
  - Usage in Pipeline
* - **KING**
  - Robust to population structure without needing PCs.
  - Initial relatedness screening and PC-AiR partitioning.
* - **PC-AiR**
  - Captures ancestry without bias from family clusters.
  - Generating ancestry PCs for regression models.
* - **PC-Relate**
  - High accuracy in admixed populations.
  - Final kinship estimation and relatedness filtering.
```

## Internal PCA Methods

The pipeline supports two methods for computing internal PCA:

```{list-table} Internal PCA Method Comparison
:widths: 20 40 40
:header-rows: 1

* - Method
  - Description
  - Output
* - **plink2**
  - Fast approximate PCA using PLINK2 on unrelated samples
  - `internal_pca_plink2.eigenvec`, `internal_pca_plink2.eigenval`
* - **pcair**
  - PC-AiR using all samples, computes PC-relate kinship and GRM
  - `pcair_pcaobj.RDS`, `pcrelate_kinship.RDS`, `pcair.grm.bin`
* - **both**
  - Run both methods
  - `internal_pca_plink2.eigenvec`, `pcair_pcaobj.RDS`
```

```yaml
internalPCA:
    method: "plink2"  # Options: "plink2", "pcair", "both"
    npc: 20           # Number of PCs for plink2 method
```

### Module 5: Standard QC
Standard GWAS quality control measures on unrelated individuals.

- **Filtering:** Exclude SNPs and individuals with >2% missingness (**Plink**).
- **MAF:** Exclude SNPs with Minor Allele Frequency < 0.01.
- **HWE:** Exclude SNPs with p-values < 1e-6 (controls) or < 1e-10 (cases). The threshold can be scaled by sample size via the ``hwe_k`` config parameter (default: null, meaning fixed threshold). When set, the effective p-value is p × 10^(−n×k). Greer et al. (2024) recommends k=0.001 for large studies.
- **Sex Check:** F-values < 0.2 assigned as female, > 0.8 as male.

### Module 6: Phasing
Phasing performed via **shapeit4.2** with reference map `chr${CHR}.b38.gmap.gz`.

Phasing is the process of estimating haplotypes from observed genotypes, determining
which alleles were inherited together from a single parent. In this pipeline, phasing
is performed via **shapeit4.2**.

The accuracy of the haplotype estimation relies on a high-resolution genetic map that
provides the recombination rates across the genome. We use the reference map: `chr${CHR}.b38.gmap.gz`.

A common metric for evaluating phasing quality is the **Switch Error Rate**, which
measures the frequency of incorrect "switches" between the maternal and paternal
haplotypes in the estimated sequence:

$$
\text{SER} = \frac{\text{Number of Switch Errors}}{\text{Total Number of Opportunities for Switch Errors}}
$$

```{list-table} Phasing Parameters and Resources
:widths: 30 70
:header-rows: 1

* - Parameter/Resource
  - Description
* - **Software**
  - **shapeit4.2**: A fast and accurate method for estimation of haplotypes.
* - **Reference Map**
  - `chr${CHR}.b38.gmap.gz`: Genetic map used to model recombination.
* - **Input Format**
  - VCF/BCF: Requires high-quality, QC-filtered genotypes from Module 6.
* - **Output Format**
  - Phased VCF: Necessary for local ancestry inference in Module 7.
```

### Module 7: Local Ancestry (RFMix or Gnomix)
This module infers local ancestry across the genome using phased genotype files and a
reference panel, such as `hg38_phased.vcf.gz`. The default estimator **rfmix** uses a
discriminative machine learning approach to assign ancestral origins to specific
chromosomal segments; **gnomix** is supported as an alternative (set
`localAncestry.method: "gnomix"`). Both run in published apptainer images pulled by
Snakemake and produce the same `.lai` output files.

For high-confidence ancestry calls, the pipeline enforces a strict threshold on the
posterior probabilities assigned to each segment. Global ancestry estimates are only
calculated for individuals where the posterior probability exceeds 0.8.

The posterior probability $P(A | G)$ represents the likelihood that a genomic
segment belongs to ancestry $A$ given the observed genotypes $G$:

$$
P(A | G) = \frac{P(G | A) P(A)}{P(G)}
$$

Config Options:

```yaml
localAncestry:
    method: "rfmix"  # "rfmix" (default) or "gnomix"
    RFMIX: true  # Legacy flag for RFMix; implied by method: "rfmix"
    test: true   # Run in test mode with reduced parameters
    thin_subjects: 0.1  # Fraction of subjects to use
```

```{list-table} Local Ancestry Configuration and Requirements
:widths: 30 70
:header-rows: 1

* - Parameter/Resource
  - Requirement/Description
* - **Input Files**
  - Must be phased VCF files from **shapeit4.2** (Module 6).
* - **Reference Panel**
  - `hg38_phased.vcf.gz`: Phased reference genotypes for known populations.
* - **Estimator**
  - `rfmix` (default) or `gnomix`; selected via `localAncestry.method`.
* - **Images**
  - RFMix: `oras://ghcr.io/coffm049/gdcgenomicsqc/rfmix:v1`; Gnomix:
    `docker://bdchen/run_gnomix:0.0.2` (see `envs/gnomix_bdchen/`).
* - **Genetic Map**
  - Requires a genetic map (recombination rates) consistent with the genome build.
* - **Confidence Threshold**
  - Posterior probability $> 0.8$ for global ancestry inclusion.
```

### Module 8: Global Ancestry Classification
This module classifies global ancestry using dimension reduction (PCA, UMAP, VAE/popVAE)
and Random Forest classification. See [](tutorial_ancestry_classification.md) for detailed usage.
Set `ancestry.model: "vae"` for popVAE latent coordinates (requires the `popvae` container)
or `"lai"` to classify from RFMix/Gnomix local-ancestry proportions.

Config Options:

```yaml
ancestry:
    threshold: 0.8  # Minimum posterior probability for confident classification
    model: "pca"    # Embedding model: pca, umap, vae/popVAE, lai ("lai" = local-ancestry proportions from RFMix or Gnomix)
```

### Module 9: TRACTOR / admixture-aware GWAS
For ancestry-aware GWAS, run the `tractor` method on local-ancestry outputs.
TRACTOR uses per-ancestry hapcounts/dosages from `extractGwasTracts`, merges
chromosomes, and filters phenotypes to KING-unrelated samples for classic
TRACTOR (`classic_sample_set: "unrelated"`). KING unrelatedness is applied to
GWAS/PCA only; phasing and RFMix/Gnomix still use the phased sample set.

```yaml
gwas:
    methods: ["tractor"]
    npc: 10
    tractor:
        num_ancestries: 5       # match the MSP ancestry count
        method: "linear"
        run_classic: true
        classic_sample_set: "unrelated"
        run_mix: false
        dir: "02-localAncestry"
        vcf_pattern: "chr{CHR}.100Mb.phased.vcf.gz"
        msp_pattern: "chr{CHR}.lai.msp.tsv"
```

`msp_pattern` may instead point at `chr{CHR}.100Mb.lai.msp.tsv`. The ABCD
chr1 100 Mb job uses the full `chr1.lai.msp.tsv` produced by
`estimateLocalAncestryPerChromosome`; TRACTOR still reads only the requested
100 Mb phased VCF. If `msp_pattern` names `chr1.lai.msp.tsv`, the pipeline can
generate it with RFMix instead of requiring a pre-existing file.

The job script `jobs/msiABCD_dairc_tractor_chr1_100Mb.SLURM` runs
`gdcgenomicsqc run_gwas` with `--rerun-incomplete --forceall`.
Tractor-Mix (`run_mix: true`) is implemented but disabled in the standard job.
`make100MbPhasedVcf` creates `chrN.100Mb.phased.vcf.gz` from the phased VCF.

A one-shot 100 Mb TRACTOR + SNP heritability job is provided as
`jobs/msiABCD_dairc_tractor_snpHerit_chr1_100Mb.SLURM` with
`config/msiABCD_dairc_tractor_snpHerit_chr1_100Mb.yaml`. It runs
`gdcgenomicsqc run_gwas run_snpHerit --rerun-incomplete --forceall`, uses 10 PCs,
uses KING-unrelated samples for both TRACTOR and `snpHerit`, keeps phasing/RFMix
on the full phased sample set, applies the same phenotype and covariates to both,
and sets `snpHerit.method: "AdjHE-RE"`. MASH spells the site-random-effect
estimator as `Method: "AdjHE"` plus a `random_groups`/`--RV` column, so the
pipeline maps `AdjHE-RE` to `AdjHE` and requires `snpHerit.RV` (for example
`ab_g_stc__site`) for a true random-effects run. With `RV: null` it runs plain
`AdjHE`. The rule normalises MASH's output so `herit.csv` always contains
`h2` and `SE` (MASH reports `var(h2)`, from which `SE = sqrt(var(h2))`).

### Module 10: Polygenic risk scores (PRS)

The PRS stage (`preparePRSInputs` → single-/multi-ancestry method rules;
targets `run_preparePRSInputs`, `run_singleAncestryPRS`,
`run_singleAncestryPRSPipelines`, `run_multiAncestryPRSPipelines`,
`run_allPRSPipelines`) can be fed three ways:

1. **Internal GWAS split** — with `gwas.prs.enabled: true`, GWAS runs on a
   discovery subset and the remaining samples are staged as the PRS target
   (`stageGwasForPrs`). `gwas.prs.source_subset` must equal
   `gwas.prs.target_subset`; use external mode (below) for cross-ancestry
   transfer.
2. **Simulation** — `phenotypeSimulation` outputs (default path of
   `preparePRSInputs`).
3. **External summary statistics** — set both `prsPipeline.external.target_bed`
   and `prsPipeline.external.target_sumstats`; `preparePRSInputs` then runs
   `workflow/scripts/prepare_external_prs_inputs.sh` instead of the simulation
   layout. No GWAS is run and **no samples are split** — the full target
   genotype set becomes the study sample.

#### External summary statistics

```yaml
prsPipeline:
    external:
        target_bed: "/path/to/genotypes"          # prefix; ".bed" optional
        target_sumstats: "/path/to/height_EUR.tsv"
        target_pheno: "/path/to/pheno.tsv"        # optional; else .fam col 6
        # optional, for multi-ancestry methods / cross-ancestry transfer:
        anc2_bed: "/path/to/genotypes"            # defaults to target_bed
        training_sumstats: "/path/to/height_AFR.tsv"
        training_pheno: "/path/to/pheno.tsv"      # defaults to target_pheno
        # optional explicit overrides: target_bim/target_fam, anc2_bim/anc2_fam
phenotypeSimulation:
    ancestries: ["AFR", "EUR"]   # labels only in external mode (see below)
```

Summary-stat files are tab-separated with a header; column names are matched
case-insensitively: `SNP` (`rsid`/`ID` also accepted), `CHR` (`CHROM`),
`A1` (`ALT`), `A2` (`REF`), `BETA` (`beta`/`b`), `SE` (`beta_se`),
`P` (`pval`/`p_value`), and optional `N` (written as `NA` when absent).
Files are normalised to `SNP CHR A1 A2 BETA SE P N` (target) and the
`rsid CHR A1 A2 beta beta_se p N` single-ancestry variant, with alleles/build
harmonised by the user beforehand. If `training_sumstats` is omitted it
defaults to the target stats, which is only meaningful for single-ancestry
methods. `n_total_gwas` in the generated single-ancestry config is taken
from the target stats' `N` column.

#### Discovery/target split (internal mode only)

`gwas.gwas_fraction` (default `0.5`) is the fraction assigned to GWAS
*discovery*; the PRS target gets the remainder (`1 − gwas_fraction`), split
per subset by `select_gwas_samples.py` with seed `gwas.seed` (default 42) —
e.g. `gwas_fraction: 0.2` puts 80% of a subset (such as AFR) in testing.
The split only happens when `gwas.prs.enabled: true`; otherwise both keep
files contain every sample. A separate `prsPipeline.gwas_fraction`/`seed`
pair controls the simulation-based `preparePRSInputs` split.

#### Which ancestries are scored

In the `preparePRSInputs` pathway the PRS stage is a two-ancestry design
driven by `phenotypeSimulation.ancestries` (default `["AFR", "EUR"]`):

- `ancestries[0]` (**ANC1**) is the **target**: single-ancestry methods score
  ANC1 only, and multi-ancestry methods score ANC1 using both ancestries'
  training statistics.
- `ancestries[1]` (**ANC2**) is the auxiliary **training** ancestry for
  multi-ancestry methods; it is not itself scored as a target.

To obtain scores *for* a different target ancestry, swap the order
(e.g. `["EUR", "AFR"]`) and re-run; running both orderings yields both
target result sets. Adding further ancestries to the list, or changing
`gwas.subsets`, does not add scored targets.

## File Naming Conventions

The pipeline uses a structured naming convention for intermediate and output files.
Each stage appends a suffix to the file prefix indicating what processing steps have
been applied:

```{list-table} Naming Convention Suffixes
:widths: 25 75
:header-rows: 1

* - Suffix
  - Meaning
* - `f1`
  - **Filter 1**: Initial QC — sample and variant missingness filtering (`--geno`, `--mind`)
* - `f1.f2`
  - **Filter 2**: Standard QC — MAF, HWE, heterozygosity, and optional sex check applied on top of f1
* - `f1.ldpruned`
  - **LD Pruned**: Variants pruned for linkage disequilibrium using `--indep-pairwise 50 5 0.2`
* - `f1.ldpruned.unrelated`
  - **Unrelated subset**: Related samples removed via KING (or other method) from the LD-pruned set
* - `f1.ldpruned.unrelated.ldpruned`
  - **LD Pruned (unrelated)**: A second LD-pruning pass applied to the unrelated subset
* - `f1.f2.ldpruned`
  - **LD Pruned (post-Standard QC)**: LD pruning applied after both QC filters
```

Example output file tree for the `full` subset:

```
OUT_DIR/
└── full/
    ├── f1.pgen                        # After initial QC
    ├── f1.f2.pgen                     # After standard QC
    ├── f1.ldpruned.pgen               # LD pruned (pre-relatedness)
    ├── f1.ldpruned.unrelated.pgen     # Unrelated samples only
    ├── f1.ldpruned.unrelated.ldpruned.pgen  # LD pruned unrelated samples
    ├── f1.f2.ldpruned.pgen            # LD pruned post-standard QC
    ├── f1.ldpruned.grm.bin            # GRM on all LD-pruned samples (pre-unrelated)
    ├── f1.ldpruned.grm.id
    ├── f1.ldpruned.grm.N.bin
    ├── f1.ldpruned.unrelated.ldpruned.grm.bin  # GRM on unrelated LD-pruned samples
    ├── f1.ldpruned.unrelated.ldpruned.grm.id
    ├── f1.ldpruned.unrelated.ldpruned.grm.N.bin
    ├── internal_pca_plink2.eigenvec   # Internal PCA (plink2)
    └── internal_pca_plink2.eigenval
```

When processing per-chromosome inputs, chromosome-specific files use the pattern
`f1_{CHR}.pgen` and `f1.f2_{CHR}.pgen`.

## Technical Implementation

### Module 1: Crossmap
```console
$ python CrossMap.py GRCh37_to_GRCh38.chain.gz prep.bed study_lifted.bed
```

### Module 2: GenotypeHarmonizer
```console
$ java -jar GenotypeHarmonizer.jar --input study_data --input_type PLINK_BED \
  --ref ALL.hgdp1kg.filtered.SNV_INDEL.38.phased.shapeit5.vcf --ref_type VCF \
  --output harmonized_data --output_type PLINK_BED
```

### Module 3: Initial QC
```console
$ plink --bfile file_stem --geno 0.02 --make-bed QC1
$ plink --bfile QC1 --mind 0.02 --make-bed --out QC2
```

### Module 4: KING and PC-AiR
```console
# Run KING to get kinship estimates
$ king -b study.bed --kinship --prefix king_results

# Example R code snippet for PC-AiR/PC-Relate via GENESIS
$ Rscript run_genesis.R --king king_results.kin0 --vcf study.vcf.gz
```

### Module 5: Standard QC (Sex Check)
```console
$ plink --bfile QC4 --check-sex
$ grep 'PROBLEM' plink.sexcheck | awk '{print $1, $2}' > sex_discrepancy.txt
```

### Module 6: Phasing
```console
# Execute shapeit4 for a specific chromosome
$ shapeit4 --input study_filtered.vcf.gz \
           --map chr${CHR}.b38.gmap.gz \
           --region ${CHR} \
           --output study_phased_chr${CHR}.vcf.gz \
           --thread 8
```

### Module 7: Local Ancestry Execution (RFMix or Gnomix)
```console
# Execute rfmix for local ancestry inference
$ rfmix -f study.phased.vcf.gz \
        -r reference_panel.phased.vcf.gz \
        -m sample_map.txt \
        -g genetic_map.txt \
        -e 2 \
        -n 5 \
        --chromosome=chr${CHR} \
        -o output_ancestry
```

### Module 8: Release Filter (Optional)

The release filter pipeline handles de-identification, release keep-list generation, derivative filtering, and validation for release datasets. It can be applied at any intermediate stage of the pipeline (post-QC, post-PCA, post-imputation, etc.).

#### Configuration

Enable with `releaseFilter.enabled: true` in `config.yaml`:

```yaml
releaseFilter:
    enabled: true
    # Core inputs (required)
    source_fam: "/path/to/QC_passed.fam"        # All post-QC subjects (raw IDs)
    identifiers: "/path/to/release_identifiers.csv"  # pscid -> release_candid (+ suffix)
    keep_list: "/path/to/keep_list.txt"         # Output for plink2 --keep
    temp_fam: "/path/to/temp.fam"               # De-identified .fam (all QC-passing)
    crosswalk: "/path/to/release_identifiers.csv"  # For de-identification step

    # Optional exclusion sources
    exclusion_sources:
        - "/path/to/HBCDexclusions.csv"
    par_visit: "/path/to/par_visit.csv"         # Eligible subjects (raw IDs)
    batch_info: "/path/to/batch_info.txt"       # Optional output
    removed_individuals: "/path/to/removed.txt" # Optional output

    # ID column names
    id_col: "IID"
    release_id_col: "release_candid"
    suffix_col: "relationship"                  # C/M column
    pscid_col: "pscid"

    # Derivative files to process
    derivatives:
        bed: "/path/to/data.bed"                # Filter with plink2 --keep
        bim: "/path/to/data.bim"
        fam: "/path/to/data.fam"
        # OR pgen/pvar/psam
        # pgen: "/path/to/data.pgen"
        # pvar: "/path/to/data.pvar"
        # psam: "/path/to/data.psam"
        grm_bin: "/path/to/grm_prefix"          # .grm.bin/.grm.id/.grm.N.bin
        grm_gz: "/path/to/grm.gz"               # Filter .grm.gz
        eigenvectors:
            - "/path/to/internal_pca_plink2.eigenvec"
        cnv_files:
            - "/path/to/CNV_slim.txt"
        cnv_col: "sample_id"
        deidentify_files:                       # Raw ID -> de-ID
            - "/path/to/external_CNV.txt"

    validate: true
```

#### Pipeline Stages

1.  **Build Release Keep** (`buildReleaseKeep`) — Reads post-QC subjects, applies par-visit and exclusion filters, maps raw IDs to release IDs via crosswalk, outputs `keep_list.txt` (for plink2 --keep) and `temp.fam` (de-identified FAM with all QC-passing subjects, preserving row order).

2.  **Filter Genomics with PLINK2** (`filterGenomicsWithPlink2` / `filterPgenWithPlink2`) — Runs `plink2 --keep keep_list.txt` on PLINK bed/bim/fam or pgen/pvar/psam.

3.  **De-identify Files** (`deidentifyFiles`) — Converts raw ID files (CNV, external files) using crosswalk (pscid -> release_candid + suffix). Supports CNV, GRM.id, eigenvec, generic tabular.

4.  **Filter Derivatives** (`filterDerivatives`) — Subsets derivatives to keep-list:
    - GRM binary (.grm.bin/.grm.id/.grm.N.bin) via matrix subsetting
    - GRM text gzipped (.grm.gz) via line filtering
    - Eigenvectors (.eigenvec) via row filtering
    - CNV files via sample_id column
    - Generic tabular files via ID column

5.  **Validate Release** (`validateRelease`) — Checks all outputs:
    - All IIDs match pattern `^\d{10}[CM]$`
    - No excluded IIDs appear in outputs
    - All output IIDs are subset of keep-list
    - GRM dimensions match .fam row count

#### Running

```bash
# Using wrapper
gdcgenomicsqc run_releaseFilter --configfile config.yaml

# Or with snakemake directly
snakemake --profile=../profiles/hpc --configfile config.yaml run_releaseFilter
```

#### Outputs

| File | Description |
|------|-------------|
| `keep_list.txt` | One-column release IIDs for `plink2 --keep` |
| `temp.fam` | De-identified .fam (all QC-passing, preserves row order) |
| `*_filtered.bed/.bim/.fam` | PLINK filtered via `--keep` |
| `*_filtered.pgen/.pvar/.psam` | PGEN filtered via `--keep` |
| `*_filtered.grm.bin/.id/.N.bin` | GRM binary subset |
| `*_filtered.grm.gz` | GRM text gzipped subset |
| `*_filtered.eigenvec` | Eigenvec row-filtered |
| `*_filtered.cnv` | CNV row-filtered by sample_id |
| `*_deid` | De-identified files (raw ID -> release ID) |
| `batch_info.txt` | Optional batch info (IID visit plate) |
| `removed_individuals.txt` | Excluded IIDs for documentation |
