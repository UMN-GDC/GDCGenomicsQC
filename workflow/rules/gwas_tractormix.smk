if GWAS_ACTIVE and "tractor" in GWAS_METHODS and TRACTOR_RUN_MIX:
    CONTAINER_TRACTORMIX = config.get("containers", {}).get(
        "tractor", "oras://ghcr.io/coffm049/gdcgenomicsqc/tractor:latest"
    )

    def _tractormix_grm_prefix(w):
        prefix = TRACTOR_MIX_GRM_PREFIX or GWAS_GRM_PREFIX
        path = Path(str(prefix))
        return path if path.is_absolute() else OUT_DIR / w.subset / path

    rule fitTractorMixNull:
        log:
            OUT_DIR / "logs" / "fitTractorMixNull_{subset}.log",
        container:
            CONTAINER_TRACTORMIX,
        conda:
            "../../envs/tractor.yml",
        threads: 4,
        resources:
            nodes=1,
            mem_mb=32000,
            runtime=360,
        input:
            grm_bin=lambda w: Path(f"{_tractormix_grm_prefix(w)}.grm.bin"),
            grm_id=lambda w: Path(f"{_tractormix_grm_prefix(w)}.grm.id"),
            grm_nbin=lambda w: Path(f"{_tractormix_grm_prefix(w)}.grm.N.bin"),
            pheno=_gwas_outdir("{subset}") / "tractor_pheno.tsv",
            covar_columns=_gwas_outdir("{subset}") / "gwas_covar.tsv.columns",
        output:
            model=_gwas_outdir("{subset}") / "tractormix.null.rds",
        params:
            method=TRACTOR_MIX_METHOD,
            grm_cutoff=TRACTOR_MIX_GRM_CUTOFF,
            grm_ridge=TRACTOR_MIX_GRM_RIDGE,
        shell:
            """
            Rscript {SCRIPTS_DIR}/fit_tractormix_null.R \
                --grm-bin {input.grm_bin} \
                --grm-id {input.grm_id} \
                --grm-nbin {input.grm_nbin} \
                --pheno {input.pheno} \
                --covar-columns {input.covar_columns} \
                --id-col IID \
                --pheno-col PHENO \
                --method {params.method} \
                --grm-cutoff {params.grm_cutoff} \
                --grm-ridge {params.grm_ridge} \
                --output {output.model}
            """

    rule runTractorMix:
        log:
            OUT_DIR / "logs" / "runTractorMix_{subset}.log",
        container:
            CONTAINER_TRACTORMIX,
        conda:
            "../../envs/tractor.yml",
        threads: 8,
        resources:
            nodes=1,
            mem_mb=32000,
            runtime=1440,
        input:
            dosage=expand(
                _gwas_outdir("{subset}") / "tractor" / "merged" / "all.anc{anc}.dosage.txt",
                anc=range(TRACTOR_NUM_ANCS),
                subset=["{subset}"],
            ),
            pheno=_gwas_outdir("{subset}") / "tractor_pheno.tsv",
            model=_gwas_outdir("{subset}") / "tractormix.null.rds",
        output:
            raw=_gwas_outdir("{subset}") / "tractormix.raw.tsv",
            sumstats=expand(
                _gwas_outdir("{subset}") / "tractormix.anc{anc}.sumstats.tsv",
                anc=range(TRACTOR_NUM_ANCS),
                subset=["{subset}"],
            ),
            joint=_gwas_outdir("{subset}") / "tractormix.joint.sumstats.tsv",
        params:
            infiles=lambda w, input: ",".join(str(path) for path in input.dosage),
            score_script=TRACTOR_MIX_SCORE_SCRIPT,
            ac_threshold=TRACTOR_MIX_AC_THRESHOLD,
            chunk_size=TRACTOR_MIX_CHUNK_SIZE,
            num_ancs=TRACTOR_NUM_ANCS,
            sumstats_prefix=lambda w: str(_gwas_outdir(w.subset) / "tractormix.anc"),
            joint=lambda w: str(_gwas_outdir(w.subset) / "tractormix.joint.sumstats.tsv"),
        shell:
            """
            Rscript {SCRIPTS_DIR}/run_tractormix.R \
                --score-script "{params.score_script}" \
                --null-model {input.model} \
                --infiles "{params.infiles}" \
                --output {output.raw} \
                --ac-threshold {params.ac_threshold} \
                --n-core {threads} \
                --chunk-size {params.chunk_size}
            n=$(($(wc -l < {input.pheno}) - 1))
            for anc in $(seq 0 $(({params.num_ancs} - 1))); do
                python {SCRIPTS_DIR}/format_gwas_sumstats.py \
                    --method tractormix \
                    --ancestry ${{anc}} \
                    --n "$n" \
                    --input {output.raw} \
                    --output {params.sumstats_prefix}${{anc}}.sumstats.tsv
            done
            python {SCRIPTS_DIR}/format_gwas_sumstats.py \
                --method tractormix_joint \
                --n "$n" \
                --input {output.raw} \
                --output {params.joint}
            """
