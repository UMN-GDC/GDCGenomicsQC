RFMIX_CONFIG = config.get("localAncestry", {})

rule estimateLocalAncestryPerChromosome:
    log:
        OUT_DIR / "logs" / "estimateLocalAncestryPerChromosome_{CHR}.log",
    container:
        "oras://ghcr.io/coffm049/gdcgenomicsqc/rfmix:v1"
    conda:
        "../../envs/rfmix.yml"
    envmodules: *[m for m in (config.get("bcftools_module"), config.get("rfmix_module")) if m]
    threads: RFMIX_CONFIG.get("rfmix_threads", 4)
    resources:
        nodes=1,
        # RFMix loads the full query+reference genotype matrix for the region,
        # so memory scales with (samples x shared markers). The 64 GB default
        # was exceeded ("Killed" by the Slurm cgroup) on the full-sample
        # chr1:1-100Mb ABCD run.
        mem_mb=RFMIX_CONFIG.get("rfmix_mem_mb", 64000),
        runtime=RFMIX_CONFIG.get("rfmix_runtime", 2880),
    input:
        vcf=OUT_DIR / "02-localAncestry" / "chr{CHR}.phased.vcf.gz",
        ref=rules.preparePhasingReference.output.vcf,
        ref_csi=rules.preparePhasingReference.output.csi,
        map=ancient(REF / "1000G_highcoverage" / "population.txt"),
        # Shared gmaps are in SHAPEIT4 format (header + pos, chr, cM); RFMIX
        # expects (chromosome, position, cM), so reshape (and skip the
        # header) a temp copy here.
        gmap=ancient(REF / "gmaps" / "hg38map.chr{CHR}.txt"),
    output:
        OUT_DIR / "02-localAncestry" / "chr{CHR}.lai.fb.tsv",
        OUT_DIR / "02-localAncestry" / "chr{CHR}.lai.msp.tsv",
        OUT_DIR / "02-localAncestry" / "chr{CHR}.lai.rfmix.Q",
        OUT_DIR / "02-localAncestry" / "chr{CHR}.lai.sis.tsv",
        tempDir=temp(directory(OUT_DIR / "02-localAncestry" / "temp{CHR}")),
    params:
        out_dir=OUT_DIR / "02-localAncestry",
        test=config.get("localAncestry", {}).get("test", False),
    shell: """
    mkdir -p {output.tempDir}
    cut -f1,7 -d' ' {input.map} > {output.tempDir}/population.txt
    sed -i '1d' {output.tempDir}/population.txt
    sed -i 's/ /\t/g' {output.tempDir}/population.txt

        awk -v c={wildcards.CHR} 'BEGIN{{OFS="\t"}} NR==1{{next}} {{print c, $1, $3}}' {input.gmap} > {output.tempDir}/genetic_map.txt

        # The 1KG reference is already renamed to bare contigs by
        # preparePhasingReference, so it matches the study VCF as-is.


    echo "RFMIX Ancestry Estimation"
    if [ "{params.test}" = "True" ] ;  then
      rfmix  \
          -f {input.vcf} \
          -r {input.ref} \
          -m {output.tempDir}/population.txt \
          -g {output.tempDir}/genetic_map.txt \
          --crf-weight=3.0 \
          -e 1 \
          -t 10 \
          -s 100 \
          --n-threads={threads} \
          -o {params.out_dir}/chr{wildcards.CHR}.lai \
          --chromosome={wildcards.CHR}
    else
      rfmix \
          -f {input.vcf} \
          -r {input.ref} \
          -m {output.tempDir}/population.txt \
          -g {output.tempDir}/genetic_map.txt \
          --n-threads={threads} \
          -o {params.out_dir}/chr{wildcards.CHR}.lai \
          --chromosome={wildcards.CHR}
    fi
"""

