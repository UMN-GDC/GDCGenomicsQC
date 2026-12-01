if INPUT_IS_PER_CHROMOSOME:

    rule concatLdPruned:
        input:
            LDpgen=expand(
                OUT_DIR / "{{subset}}" / "f1.ldpruned_{CHR}.pgen", CHR=CHROMOSOMES
            ),
            LDpvar=expand(
                OUT_DIR / "{{subset}}" / "f1.ldpruned_{CHR}.pvar", CHR=CHROMOSOMES
            ),
            LDpsam=expand(
                OUT_DIR / "{{subset}}" / "f1.ldpruned_{CHR}.psam", CHR=CHROMOSOMES
            ),
        output:
            LDpgen=OUT_DIR / "{subset}" / "f1.ldpruned.pgen",
            LDpvar=OUT_DIR / "{subset}" / "f1.ldpruned.pvar",
            LDpsam=OUT_DIR / "{subset}" / "f1.ldpruned.psam",
            tempDir=temp(
                directory(OUT_DIR / "{subset}" / "intermediates" / "ldpruned_concat")
            ),
        log:
            OUT_DIR / "logs" / "concatLdPruned_{subset}.log",
        conda:
            "../../envs/ancNreport.yml"
        container:
            "docker://gfanz/plink2:latest"
        envmodules:
            *([config.get("plink_module")] if config.get("plink_module") else []),
        threads: 4
        resources:
            nodes=1,
            mem_mb=16000,
            runtime=60,
        params:
            output_prefix=lambda wildcards, output: output.LDpgen[:-5],
            single_pgen=lambda wildcards, input: input.LDpgen[0] if len(input.LDpgen) == 1 else "",
            single_pvar=lambda wildcards, input: input.LDpvar[0] if len(input.LDpvar) == 1 else "",
            single_psam=lambda wildcards, input: input.LDpsam[0] if len(input.LDpsam) == 1 else "",
        shell:
            """
            mkdir -p {output.tempDir}
            if [ -n "{params.single_pgen}" ]; then
                cp {params.single_pgen} {output.LDpgen}
                cp {params.single_pvar} {output.LDpvar}
                cp {params.single_psam} {output.LDpsam}
            else
                >{output.tempDir}/mergelist.txt
                for f in {input.LDpgen}; do
                    echo "${{f%.pgen}}" >>{output.tempDir}/mergelist.txt
                done
                plink2 --pmerge-list {output.tempDir}/mergelist.txt \
                    --make-pgen \
                    --threads {threads} \
                    --out {params.output_prefix}
            fi
            """
