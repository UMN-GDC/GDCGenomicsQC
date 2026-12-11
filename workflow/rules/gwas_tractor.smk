if GWAS_ACTIVE and "tractor" in GWAS_METHODS:
    CONTAINER_TRACTOR = config.get("containers", {}).get(
        "tractor", "oras://ghcr.io/coffm049/gdcgenomicsqc/tractor:latest"
    )

    rule extractGwasTracts:
        log:
            OUT_DIR / "logs" / "extractGwasTracts_{subset}_{CHR}.log",
        container:
            CONTAINER_TRACTOR,
        conda:
            "../../envs/tractor.yml",
        threads: 4,
        resources:
            nodes=1,
            mem_mb=16000,
            runtime=720,
        wildcard_constraints:
            CHR=CHR_REGEX,
        input:
            vcf=lambda w: _tractor_input(TRACTOR_VCF_PATTERN, w),
            msp=lambda w: _tractor_input(TRACTOR_MSP_PATTERN, w),
        output:
            dosage=expand(
                _gwas_outdir("{subset}")
                / "tractor"
                / f"{_TRACTOR_PREFIX_TEMPLATE}.anc{{anc}}.dosage.txt",
                anc=range(TRACTOR_NUM_ANCS),
                subset=["{subset}"],
                CHR=["{CHR}"],
            ),
            hapcount=expand(
                _gwas_outdir("{subset}")
                / "tractor"
                / f"{_TRACTOR_PREFIX_TEMPLATE}.anc{{anc}}.hapcount.txt",
                anc=range(TRACTOR_NUM_ANCS),
                subset=["{subset}"],
                CHR=["{CHR}"],
            ),
        params:
            num_ancs=TRACTOR_NUM_ANCS,
            out_dir=lambda w: _gwas_outdir(w.subset) / "tractor",
        shell:
            """
            python /opt/Tractor/scripts/extract_tracts.py \
                --vcf {input.vcf} \
                --msp {input.msp} \
                --num-ancs {params.num_ancs} \
                --output-dir {params.out_dir}
            """

    rule mergeGwasTracts:
        log:
            OUT_DIR / "logs" / "mergeGwasTracts_{subset}.log",
        container:
            CONTAINER_TRACTOR,
        conda:
            "../../envs/tractor.yml",
        threads: 1,
        resources:
            nodes=1,
            mem_mb=8000,
            runtime=60,
        input:
            dosage=expand(
                _gwas_outdir("{subset}")
                / "tractor"
                / f"{_TRACTOR_PREFIX_TEMPLATE}.anc{{anc}}.dosage.txt",
                anc=range(TRACTOR_NUM_ANCS),
                subset=["{subset}"],
                CHR=LOCAL_ANCESTRY_CHROMOSOMES,
            ),
            hapcount=expand(
                _gwas_outdir("{subset}")
                / "tractor"
                / f"{_TRACTOR_PREFIX_TEMPLATE}.anc{{anc}}.hapcount.txt",
                anc=range(TRACTOR_NUM_ANCS),
                subset=["{subset}"],
                CHR=LOCAL_ANCESTRY_CHROMOSOMES,
            ),
        output:
            dosage=expand(
                _gwas_outdir("{subset}") / "tractor" / "merged" / "all.anc{anc}.dosage.txt",
                anc=range(TRACTOR_NUM_ANCS),
                subset=["{subset}"],
            ),
            hapcount=expand(
                _gwas_outdir("{subset}") / "tractor" / "merged" / "all.anc{anc}.hapcount.txt",
                anc=range(TRACTOR_NUM_ANCS),
                subset=["{subset}"],
            ),
        params:
            num_ancs=TRACTOR_NUM_ANCS,
            src_dir=lambda w: _gwas_outdir(w.subset) / "tractor",
            out_dir=lambda w: _gwas_outdir(w.subset) / "tractor" / "merged",
        shell:
            """
            mkdir -p {params.out_dir}
            for anc in $(seq 0 $(({params.num_ancs} - 1))); do
                awk 'FNR == 1 && NR != 1 {{next}} {{print}}' \
                    {params.src_dir}/*.anc${{anc}}.dosage.txt \
                    > {params.out_dir}/all.anc${{anc}}.dosage.txt
                awk 'FNR == 1 && NR != 1 {{next}} {{print}}' \
                    {params.src_dir}/*.anc${{anc}}.hapcount.txt \
                    > {params.out_dir}/all.anc${{anc}}.hapcount.txt
            done
            """

    if TRACTOR_RUN_CLASSIC and TRACTOR_CLASSIC_UNRELATED:

        def _tractor_unrelated_ids(w):
            if TRACTOR_UNRELATED_IDS:
                path = Path(str(TRACTOR_UNRELATED_IDS))
                return path if path.is_absolute() else OUT_DIR / w.subset / path
            return OUT_DIR / w.subset / (GWAS_GRM_PREFIX + ".unrelated_ids.txt")

        rule filterTractorUnrelatedPheno:
            log:
                OUT_DIR / "logs" / "filterTractorUnrelatedPheno_{subset}.log",
            container:
                CONTAINER_ANCNREPORT,
            conda:
                "../../envs/ancNreport.yml",
            threads: 1,
            resources:
                nodes=1,
                mem_mb=4000,
                runtime=10,
            input:
                pheno=_gwas_outdir("{subset}") / "tractor_pheno.tsv",
                ids=lambda w: _tractor_unrelated_ids(w),
            output:
                pheno=_gwas_outdir("{subset}") / "tractor_pheno.unrelated.tsv",
            shell:
                """
                awk 'NR == FNR {{
                        if (FNR == 1 && $1 ~ /^#/) next
                        if (NF >= 2) {{ keep[$1] = 1; keep[$2] = 1 }} else {{ keep[$1] = 1 }}
                        next
                    }}
                    FNR == 1 || ($2 in keep) || ($1 in keep)' \
                    {input.ids} {input.pheno} > {output.pheno}
                """

    if TRACTOR_RUN_CLASSIC:

        rule runTractor:
            log:
                OUT_DIR / "logs" / "runTractor_{subset}.log",
            container:
                CONTAINER_TRACTOR,
            conda:
                "../../envs/tractor.yml",
            threads: 4,
            resources:
                nodes=1,
                mem_mb=64000,
                runtime=1040,
            input:
                dosage=expand(
                    _gwas_outdir("{subset}") / "tractor" / "merged" / "all.anc{anc}.dosage.txt",
                    anc=range(TRACTOR_NUM_ANCS),
                    subset=["{subset}"],
                ),
                hapcount=expand(
                    _gwas_outdir("{subset}") / "tractor" / "merged" / "all.anc{anc}.hapcount.txt",
                    anc=range(TRACTOR_NUM_ANCS),
                    subset=["{subset}"],
                ),
                pheno=lambda w: _gwas_outdir(w.subset)
                / (
                    f"tractor_pheno{TRACTOR_CLASSIC_SUFFIX}.tsv"
                    if TRACTOR_CLASSIC_UNRELATED
                    else "tractor_pheno.tsv"
                ),
                covar_columns=_gwas_outdir("{subset}") / "gwas_covar.tsv.columns",
            output:
                raw=_gwas_outdir("{subset}") / f"tractor{TRACTOR_CLASSIC_SUFFIX}.raw.tsv",
                sumstats=expand(
                    _gwas_outdir("{subset}")
                    / f"tractor{TRACTOR_CLASSIC_SUFFIX}.anc{{anc}}.sumstats.tsv",
                    anc=TRACTOR_OUTPUT_ANCESTRIES,
                    subset=["{subset}"],
                ),
            params:
                hapdose=lambda w: str(_gwas_outdir(w.subset) / "tractor" / "merged" / "all"),
                out_prefix=lambda w: str(
                    _gwas_outdir(w.subset) / f"tractor{TRACTOR_CLASSIC_SUFFIX}.raw"
                ),
                sumstats_prefix=lambda w: str(
                    _gwas_outdir(w.subset) / f"tractor{TRACTOR_CLASSIC_SUFFIX}.anc"
                ),
                output_ancestries=" ".join(str(anc) for anc in TRACTOR_OUTPUT_ANCESTRIES),
                method=TRACTOR_METHOD,
                covar_flag=lambda w, input: (
                    '--covarcollist "$(python '
                    + str(SCRIPTS_DIR / "apply_source_filters.py")
                    + " covar-columns --columns-file "
                    + str(input.covar_columns)
                    + " --pheno-file "
                    + str(input.pheno)
                    + " --report "
                    + str(_gwas_outdir(w.subset) / "tractor_covar.filter_report.json")
                    + ')"'
                ),
            shell:
                """
                Rscript /opt/Tractor/scripts/run_tractor.R \
                    --hapdose {params.hapdose} \
                    --phenofile {input.pheno} \
                    --sampleidcol IID \
                    --phenocol PHENO \
                    --method {params.method} \
                    --chunksize 5000 \
                    --nthreads {threads} \
                    {params.covar_flag} \
                    --output {output.raw}
                for anc in {params.output_ancestries}; do
                    python {SCRIPTS_DIR}/format_gwas_sumstats.py \
                        --method tractor \
                        --ancestry ${{anc}} \
                        --input {output.raw} \
                        --output {params.sumstats_prefix}${{anc}}.sumstats.tsv
                done
                """
