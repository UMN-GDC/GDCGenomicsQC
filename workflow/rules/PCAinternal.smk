INTERNAL_PCA_METHOD = config.get("internalPCA", {}).get("method", "plink2")


rule runPcairInternalPca:
    input:
        pgen=OUT_DIR / "{subset}" / "f1.b38.f2.ldpruned.pgen",
        pvar=OUT_DIR / "{subset}" / "f1.b38.f2.ldpruned.pvar",
        psam=OUT_DIR / "{subset}" / "f1.b38.f2.ldpruned.psam",
    output:
        eigenvec=OUT_DIR / "{subset}" / "internal_pca.eigenvec",
        eigenval=OUT_DIR / "{subset}" / "internal_pca.eigenval",
        gds=temp(OUT_DIR / "{subset}" / "intermediates" / "LDpruned.gds"),
        seq_gds=temp(OUT_DIR / "{subset}" / "intermediates" / "LDpruned_seq.gds"),
        pcaobj=OUT_DIR / "{subset}" / "pcair_pcaobj.RDS",
        pcrelate=OUT_DIR / "{subset}" / "pcrelate_kinship.RDS",
        unrels=OUT_DIR / "{subset}" / "pcair_unrelated_ids.txt",
        coords=OUT_DIR / "{subset}" / "pcair_coordinates.tsv",
        grm=OUT_DIR / "{subset}" / "pcair.grm.bin",
        grmid=OUT_DIR / "{subset}" / "pcair.grm.id",
        grmN=OUT_DIR / "{subset}" / "pcair.grm.N.bin",
    log:
        OUT_DIR / "logs" / "runPcairInternalPca_{subset}.log",
    conda:
        "../../envs/ancNreport.yml"
    container:
        "oras://ghcr.io/coffm049/gdcgenomicsqc/ancnreport:latest"
    envmodules:
        *[m for m in (config.get("plink_module"), config.get("R_module")) if m],
    threads: 8
    resources:
        nodes=1,
        mem_mb=32000,
        runtime=1440,
    params:
        out_dir=OUT_DIR / "{subset}",
        input_prefix=lambda wildcards, input: input.pgen[:-4],
        scripts_dir=SCRIPTS_DIR,
    shell:
        """
        if [[ "{INTERNAL_PCA_METHOD}" != "pcair" && "{INTERNAL_PCA_METHOD}" != "both" ]]; then
            echo "Skipping PC-AiR (method={INTERNAL_PCA_METHOD})"
            exit 0
        fi

        echo "Running PC-AiR internal PCA"

        mkdir -p "$(dirname {output.eigenvec})"

        echo "Converting pgen to bed format..."
        plink2 --pfile {params.input_prefix} --make-bed --out {params.input_prefix}

        Rscript {params.scripts_dir}/run_pcair_pcrelate.R \
            "{params.input_prefix}" \
            "{params.out_dir}" \
            "{output.gds}" \
            "{output.seq_gds}"

        echo "Creating GRM with plink2 using unrelated samples..."
        plink2 --bfile {params.input_prefix} \
            --keep {output.unrels} \
            --make-grm-bin \
            --out {params.out_dir}/pcair_grm

        mv {params.out_dir}/pcair_grm.grm.bin {output.grm}
        mv {params.out_dir}/pcair_grm.grm.id {output.grmid}
        mv {params.out_dir}/pcair_grm.grm.N.bin {output.grmN}

        echo "PC-AiR completed"
        """


rule runPlink2ApproximatePca:
    input:
        pgen=OUT_DIR / "{subset}" / "f1.b38.ldpruned.unrelated.ldpruned.pgen",
        pvar=OUT_DIR / "{subset}" / "f1.b38.ldpruned.unrelated.ldpruned.pvar",
        psam=OUT_DIR / "{subset}" / "f1.b38.ldpruned.unrelated.ldpruned.psam",
    output:
        eigenvec=OUT_DIR / "{subset}" / "internal_pca_plink2.eigenvec",
        eigenval=OUT_DIR / "{subset}" / "internal_pca_plink2.eigenval",
        tmpdir=temp(
            directory(OUT_DIR / "{subset}" / "intermediates" / "plink2_pca_tmp")
        ),
    log:
        OUT_DIR / "logs" / "runPlink2ApproximatePca_{subset}.log",
    conda:
        "../../envs/ancNreport.yml"
    container:
        "docker://gfanz/plink2:latest"
    envmodules:
        *([config.get("plink_module")] if config.get("plink_module") else []),
    threads: 8
    resources:
        nodes=1,
        mem_mb=32000,
        runtime=1040,
    params:
        input_prefix=lambda wildcards, input: input.pgen[:-5],
        npc=config.get("internalPCA", {}).get("npc", 20),
        maf=config.get("internalPCA", {}).get(
            "maf", config.get("pca_min_maf", 0.05)
        ),
        indep_pairwise=config.get("internalPCA", {}).get(
            "indep_pairwise", "200 50 0.05"
        ),
        max_variants=config.get("internalPCA", {}).get("max_variants", 150000),
    shell:
        """
        if [[ "{INTERNAL_PCA_METHOD}" != "plink2" && "{INTERNAL_PCA_METHOD}" != "both" ]]; then
            echo "Skipping PLINK2 PCA (method={INTERNAL_PCA_METHOD})"
            exit 0
        fi

        echo "Running PLINK2 approx PCA on unrelated samples"

        mkdir -p "$(dirname {output.eigenvec})"
        mkdir -p {output.tmpdir}

        PCA_IN_PREFIX="{params.input_prefix}"
        PCA_TMP_PREFIX="{output.tmpdir}/unrelated"
        MAF_ARG=""
        if [ -n "{params.maf}" ] && [ "{params.maf}" != "None" ]; then
            MAF_ARG="--maf {params.maf}"
        fi

        plink2 --pfile "$PCA_IN_PREFIX" $MAF_ARG \
            --make-pgen --out "$PCA_TMP_PREFIX.maf" --threads {threads}
        PCA_IN_PREFIX="$PCA_TMP_PREFIX.maf"

        if [ -n "{params.indep_pairwise}" ] && [ "{params.indep_pairwise}" != "None" ]; then
            plink2 --pfile "$PCA_IN_PREFIX" \
                --indep-pairwise {params.indep_pairwise} \
                --out "$PCA_TMP_PREFIX.indep" --threads {threads}
            plink2 --pfile "$PCA_IN_PREFIX" \
                --extract "$PCA_TMP_PREFIX.indep.prune.in" \
                --make-pgen --out "$PCA_TMP_PREFIX.ldpruned" --threads {threads}
            PCA_IN_PREFIX="$PCA_TMP_PREFIX.ldpruned"
        fi

        VARIANT_COUNT=$(wc -l < "${{PCA_IN_PREFIX}}.pvar")
        echo "PCA candidate variants: $VARIANT_COUNT"
        if [ -n "{params.max_variants}" ] && [ "{params.max_variants}" != "None" ] && [ "$VARIANT_COUNT" -gt "{params.max_variants}" ]; then
            echo "Thinning PCA input from $VARIANT_COUNT to {params.max_variants} variants"
            plink2 --pfile "$PCA_IN_PREFIX" \
                --thin-count {params.max_variants} \
                --make-pgen --out "$PCA_TMP_PREFIX.thinned" --threads {threads}
            PCA_IN_PREFIX="$PCA_TMP_PREFIX.thinned"
        fi

        plink2 --pfile "$PCA_IN_PREFIX" \
            --make-bed --out "$PCA_TMP_PREFIX" --threads {threads}

        PCA_OUT_PREFIX="{output.eigenvec}"
        PCA_OUT_PREFIX="${{PCA_OUT_PREFIX%.eigenvec}}"
        plink2 --bfile "$PCA_TMP_PREFIX" \
            --pca approx {params.npc} \
            --out "$PCA_OUT_PREFIX" --threads {threads}

        echo "PLINK2 approx PCA completed"
        """


rule plot_pcair_pcs:
    input:
        coords=OUT_DIR / "{subset}" / "pcair_coordinates.tsv",
    output:
        plot=report(
            OUT_DIR / "{subset}" / "figures" / "pcair_pcs.svg",
            caption="../../report/pcair.rst",
            category="Internal PCA",
        ),
    log:
        OUT_DIR / "logs" / "plot_pcair_pcs_{subset}.log",
    conda:
        "../../envs/ancNreport.yml"
    container:
        "oras://ghcr.io/coffm049/gdcgenomicsqc/ancnreport:latest"
    envmodules:
        *([config.get("R_module")] if config.get("R_module") else []),
    threads: 1
    resources:
        nodes=1,
        mem_mb=8000,
        runtime=30,
    params:
        color_col=config.get("internalPCA", {}).get("color_by", "None"),
        pheno_file=config.get("internalPCA", {}).get("phenotype_file", "None"),
        scripts_dir=SCRIPTS_DIR,
    shell:
        """
        mkdir -p "$(dirname {output.plot})"
        Rscript {params.scripts_dir}/plotPCAIR.R \
            --coords {input.coords} \
            --out {output.plot} \
            --color-col {params.color_col} \
            --pheno-file {params.pheno_file}
        """
