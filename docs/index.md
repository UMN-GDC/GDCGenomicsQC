# Welcome to the GDC Documentation!

[![CI](https://img.shields.io/github/actions/workflow/status/UMN-GDC/GDCGenomicsQC/ci.yml?branch=main&logo=githubactions)](https://github.com/UMN-GDC/GDCGenomicsQC/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24493478.svg)](https://doi.org/10.5281/zenodo.24493478)
[![RRID](https://img.shields.io/badge/RRID-SCR_029468-blue)](https://scicrunch.org/resources/data/record/nlx_154697-1/SCR_029468/view)
[![bio.tools](https://img.shields.io/badge/bio.tools-GDCGenomicsQC-blue)](https://bio.tools/gdcgenomicsqc)
[![WorkflowHub](https://img.shields.io/badge/WorkflowHub-2424-blue)](https://workflowhub.eu/workflows/2424)
[![Release](https://img.shields.io/github/v/release/UMN-GDC/GDCGenomicsQC?logo=github)](https://github.com/UMN-GDC/GDCGenomicsQC/releases)

This project provides tools and pipelines for interacting with the
Genomic Data Commons (GDC). It is designed to run efficiently on
high-performance clusters like the UMN MSI Agate cluster.

````{toctree}
:maxdepth: 2
:caption: Contents:

installation
new_hpc_setup
genomics
usage
tutorial_qc_pipeline
tutorial_ancestry_classification
tutorial_1kg_assembly
tutorial_heritability
tutorial_phenotype_simulation
tutorial_release_filter
filtering
dev_environments
linux_cheatsheet
reference_output_formats
reference_plink2_commands
````

## Getting Started

**Recommended Learning Pathway:**

1. [](04-projects/pipeline/GDCGenomicsQC/docs/installation.md) - Set up software environment
2. [](usage.md) - Learn how to run the pipeline
3. [](tutorial_1kg_assembly.md) - Download reference data
4. [](tutorial_qc_pipeline.md) - Run quality control
5. [](tutorial_ancestry_classification.md) - Classify ancestry
6. [](tutorial_phenotype_simulation.md) - Simulate phenotypes for method testing
7. [](tutorial_heritability.md) - Estimate heritability (with real phenotypes)
8. [](tutorial_release_filter.md) - Release filter: de-ID, filtering, validation

**Quick Setup (MSI/UMN HPC):**

```bash
module use /path/to/GDCGenomicsQC/envs
module load gdcgenomicsMSI
conda activate snakemake
cd GDCGenomicsQC
snakemake --version
```

**See also:** [](usage.md) for detailed instructions on running the pipeline with module load or local snakemake.

## Indices and tables

- {ref}`genindex`
- {ref}`modindex`
- {ref}`search`
