import sys

SNP_HERIT_CONFIG = config.get("snpHerit", {})
SNP_HERIT_ACTIVE = bool(SNP_HERIT_CONFIG.get("pheno"))
SNP_HERIT_OUT = SNP_HERIT_CONFIG.get("out")
SNP_HERIT_GRM_PREFIX = SNP_HERIT_CONFIG.get("grm_prefix")
SNP_HERIT_PCA_INPUT = SNP_HERIT_CONFIG.get("pca_input")
SNP_HERIT_SUBSET = SNP_HERIT_CONFIG.get("subset")
SNP_HERIT_DAG_OUTPUT = SNP_HERIT_CONFIG.get("output", "03-snpHeritability/herit.csv")

if SNP_HERIT_CONFIG:
    if SNP_HERIT_CONFIG.get("covar") and not SNP_HERIT_CONFIG.get("pheno"):
        raise ValueError(
            "snpHerit.pheno must be specified in config when covar is specified"
        )
    valid_methods = [
        "AdjHE",
        "AdjHE-RE",
        "AdjHE_fixed",
        "AdjHE_mixed",
        "AdjHE_random",
        "GCTA",
        "PredLMM",
        "SWD",
        "Combat",
        "Covbat",
    ]
    method = SNP_HERIT_CONFIG.get("method", "AdjHE")
    if method not in valid_methods:
        raise ValueError(f"snpHerit.method must be one of {valid_methods}")
    if method == "AdjHE-RE" and not SNP_HERIT_CONFIG.get("RV"):
        print(
            "WARNING: snpHerit.method is AdjHE-RE but snpHerit.RV is not set. "
            "MASH will run AdjHE without site random effects. Set RV to the "
            "site column (e.g. ab_g_stc__site) to run AdjHE-RE.",
            file=sys.stderr,
        )

    if SNP_HERIT_ACTIVE:
        has_out = bool(SNP_HERIT_OUT)
        has_grm = bool(SNP_HERIT_GRM_PREFIX)
        has_pca = bool(SNP_HERIT_PCA_INPUT)
        if has_out or has_grm or has_pca:
            if not (has_out and has_grm and has_pca):
                raise ValueError(
                    "snpHerit: must specify all of (out, grm_prefix, pca_input) "
                    "for external mode, or none for DAG mode"
                )
            SNP_HERIT_EXTERNAL = True
        else:
            SNP_HERIT_EXTERNAL = False

import json


def _mash_config(
    prefix,
    pheno,
    out,
    npc,
    mpheno,
    eigenvec,
    covar=None,
    covar_discrete=None,
    qcovar=None,
    pheno_filter=None,
    covar_filter=None,
    loop_covars=False,
    random_groups=None,
    Naive=False,
    std=None,
    k=None,
    RV=None,
    na_values=None,
):
    requested_method = SNP_HERIT_CONFIG.get("method", "AdjHE")
    # MASH implements AdjHE-RE (site random effects) as Method="AdjHE" plus
    # random_groups/--RV. It does not recognise "AdjHE-RE" as a Method name;
    # passing it through silently produces a result row without h2/SE.
    mash_method = "AdjHE" if requested_method == "AdjHE-RE" else requested_method
    cfg = {
        "prefix": str(prefix),
        "pheno": [str(p) for p in (pheno if isinstance(pheno, list) else [pheno])],
        "out": str(out),
        "npc": [int(n) for n in (npc if isinstance(npc, list) else [npc])],
        "Method": mash_method,
        "iid_col": SNP_HERIT_CONFIG.get("iid_col", "IID"),
        "fid_col": SNP_HERIT_CONFIG.get("fid_col", "FID"),
        "PC": str(eigenvec),
        "loop_covars": loop_covars,
        "random_groups": RV if RV else None,
        "Naive": Naive,
    }
    # mpheno: "ALL" (case-insensitive) runs across all phenotypes in the
    # phenotype file; otherwise a list of column names or indices.
    if isinstance(mpheno, str) and mpheno.lower() == "all":
        cfg["mpheno"] = "ALL"
    else:
        cfg["mpheno"] = [
            str(m) for m in (mpheno if isinstance(mpheno, list) else [mpheno])
        ]
    if covar:
        cfg["covar"] = (
            [str(c) for c in covar] if isinstance(covar, list) else str(covar)
        )
    # qcovar/covar_discrete: null (None) -> use ALL covariate columns;
    # empty list [] -> use NO covariates; list -> exactly those columns.
    # Pass through explicitly so MASH can distinguish null from empty set.
    if qcovar is not None:
        cfg["qcovar"] = qcovar
    if covar_discrete is not None:
        cfg["covar_discrete"] = covar_discrete
    if na_values is not None:
        cfg["na_values"] = na_values
    if pheno_filter:
        cfg["pheno_filter"] = pheno_filter
    if covar_filter:
        cfg["covar_filter"] = covar_filter
    if std:
        cfg["std"] = std
    if k is not None:
        cfg["k"] = k
    if RV:
        cfg["RV"] = RV
    return json.dumps(cfg, indent=2)


if SNP_HERIT_ACTIVE:

    if SNP_HERIT_EXTERNAL:

        rule estimateSnpHeritability:
            input:
                grm_bin=Path(f"{SNP_HERIT_GRM_PREFIX}.grm.bin"),
                grm_id=Path(f"{SNP_HERIT_GRM_PREFIX}.grm.id"),
                grm_Nbin=Path(f"{SNP_HERIT_GRM_PREFIX}.grm.N.bin"),
                eigenvec=SNP_HERIT_PCA_INPUT,
            output:
                estimates=Path(SNP_HERIT_OUT),
            conda:
                "../../envs/mash.yml"
            container:
                "oras://ghcr.io/coffm049/gdcgenomicsqc/mash:v1.1"
            envmodules:
                *([config.get("R_module")] if config.get("R_module") else []),
            threads: 8
            resources:
                nodes=1,
                mem_mb=32000,
                runtime=720,
            params:
                argfile=Path(SNP_HERIT_OUT).with_suffix(".json"),
                mash_config=lambda w: _mash_config(
                    prefix=SNP_HERIT_GRM_PREFIX,
                    pheno=SNP_HERIT_CONFIG["pheno"],
                    out=Path(SNP_HERIT_OUT).with_suffix(""),
                    npc=SNP_HERIT_CONFIG.get("npc", 10),
                    mpheno=SNP_HERIT_CONFIG.get("mpheno", 1),
                    eigenvec=SNP_HERIT_PCA_INPUT,
                    covar=SNP_HERIT_CONFIG.get("covar"),
                    qcovar=SNP_HERIT_CONFIG.get("qcovar"),
                    covar_discrete=SNP_HERIT_CONFIG.get("covar_discrete"),
                    pheno_filter=SNP_HERIT_CONFIG.get("pheno_filter"),
                    covar_filter=SNP_HERIT_CONFIG.get("covar_filter"),
                    loop_covars=SNP_HERIT_CONFIG.get("loop_covars", False),
                    random_groups=SNP_HERIT_CONFIG.get("RV"),
                    Naive=SNP_HERIT_CONFIG.get("Naive", False),
                    std=SNP_HERIT_CONFIG.get("std"),
                    k=SNP_HERIT_CONFIG.get("k"),
                    RV=SNP_HERIT_CONFIG.get("RV"),
                    na_values=SNP_HERIT_CONFIG.get("na_values"),
                ),
            shell:
                """
                mkdir -p "$(dirname {output.estimates})"
                cat >{params.argfile} <<'EOF'
{params.mash_config}
EOF
                python {SCRIPTS_DIR}/run_mash_filtered.py --argfile {params.argfile}
                python {SCRIPTS_DIR}/normalize_mash_herit.py {output.estimates}
                """

    else:

        rule estimateSnpHeritability:
            input:
                grm_bin=OUT_DIR
                / "{subset}"
                / "f1.b38.ldpruned.unrelated.ldpruned.grm.bin",
                grm_id=OUT_DIR
                / "{subset}"
                / "f1.b38.ldpruned.unrelated.ldpruned.grm.id",
                grm_Nbin=OUT_DIR
                / "{subset}"
                / "f1.b38.ldpruned.unrelated.ldpruned.grm.N.bin",
                eigenvec=OUT_DIR / "{subset}" / "internal_pca_plink2.eigenvec",
            output:
                estimates=OUT_DIR / "{subset}" / SNP_HERIT_DAG_OUTPUT,
            conda:
                "../../envs/mash.yml"
            container:
                "oras://ghcr.io/coffm049/gdcgenomicsqc/mash:v1.1"
            envmodules:
                *([config.get("R_module")] if config.get("R_module") else []),
            threads: 8
            resources:
                nodes=1,
                mem_mb=32000,
                runtime=720,
            params:
                argfile=lambda w: OUT_DIR
                / w.subset
                / Path(SNP_HERIT_DAG_OUTPUT).parent
                / "mash_config.json",
                mash_config=lambda w: _mash_config(
                    prefix=OUT_DIR / w.subset / "f1.b38.ldpruned.unrelated.ldpruned",
                    pheno=SNP_HERIT_CONFIG["pheno"],
                    out=OUT_DIR
                    / w.subset
                    / Path(SNP_HERIT_DAG_OUTPUT).with_suffix(""),
                    npc=SNP_HERIT_CONFIG.get("npc", 10),
                    mpheno=SNP_HERIT_CONFIG.get("mpheno", 1),
                    eigenvec=OUT_DIR / w.subset / "internal_pca_plink2.eigenvec",
                    covar=SNP_HERIT_CONFIG.get("covar"),
                    qcovar=SNP_HERIT_CONFIG.get("qcovar"),
                    covar_discrete=SNP_HERIT_CONFIG.get("covar_discrete"),
                    pheno_filter=SNP_HERIT_CONFIG.get("pheno_filter"),
                    covar_filter=SNP_HERIT_CONFIG.get("covar_filter"),
                    loop_covars=SNP_HERIT_CONFIG.get("loop_covars", False),
                    random_groups=SNP_HERIT_CONFIG.get("RV"),
                    Naive=SNP_HERIT_CONFIG.get("Naive", False),
                    std=SNP_HERIT_CONFIG.get("std"),
                    k=SNP_HERIT_CONFIG.get("k"),
                    RV=SNP_HERIT_CONFIG.get("RV"),
                    na_values=SNP_HERIT_CONFIG.get("na_values"),
                ),
            shell:
                """
                mkdir -p "$(dirname {output.estimates})"
                cat >{params.argfile} <<'EOF'
{params.mash_config}
EOF
                python {SCRIPTS_DIR}/run_mash_filtered.py --argfile {params.argfile}
                python {SCRIPTS_DIR}/normalize_mash_herit.py {output.estimates} --ancestry {wildcards.subset}
                """


SIM_CFG = config.get("phenotypeSimulation", {})
if SIM_CFG.get("enabled", False):
    if not SIM_CFG.get("ancestries"):
        raise ValueError(
            "phenotypeSimulation.ancestries must be specified when enabled"
        )

    def get_sim_cfg(sim_name):
        for s in SIM_CFG.get("simulations", []):
            if s.get("name") == sim_name:
                return s
        return {}

    rule estimateSnpHeritabilitySimulated:
        input:
            grm_bin=OUT_DIR
            / "{subset}"
            / "simulations"
            / "{sim_name}"
            / "simulated.grm.bin",
            grm_id=OUT_DIR
            / "{subset}"
            / "simulations"
            / "{sim_name}"
            / "simulated.grm.id",
            grm_Nbin=OUT_DIR
            / "{subset}"
            / "simulations"
            / "{sim_name}"
            / "simulated.grm.N.bin",
            eigenvec=OUT_DIR
            / "{subset}"
            / "simulations"
            / "{sim_name}"
            / "simulated.eigenvec",
            pheno=OUT_DIR
            / "{subset}"
            / "simulations"
            / "{sim_name}"
            / "simulated_pheno1.pheno",
        output:
            estimates=OUT_DIR / "{subset}" / "simulations" / "{sim_name}" / "herit.csv",
        conda:
            "../../envs/mash.yml"
        container:
            "oras://ghcr.io/coffm049/gdcgenomicsqc/mash:v1.1"
        envmodules:
            *([config.get("R_module")] if config.get("R_module") else []),
        threads: 8
        resources:
            nodes=1,
            mem_mb=32000,
            runtime=720,
        params:
            argfile=lambda w: OUT_DIR
            / w.subset
            / "simulations"
            / w.sim_name
            / "mash_config.json",
            mash_config=lambda w: _mash_config(
                prefix=OUT_DIR / w.subset / "simulations" / w.sim_name / "simulated",
                pheno=[
                    OUT_DIR
                    / w.subset
                    / "simulations"
                    / w.sim_name
                    / "simulated_pheno1.pheno"
                ],
                out=OUT_DIR / w.subset / "simulations" / w.sim_name / "herit",
                npc=SNP_HERIT_CONFIG.get("npc", 10),
                mpheno=SNP_HERIT_CONFIG.get("mpheno", 1),
                eigenvec=OUT_DIR
                / w.subset
                / "simulations"
                / w.sim_name
                / "simulated.eigenvec",
                covar=SNP_HERIT_CONFIG.get("covar"),
                qcovar=SNP_HERIT_CONFIG.get("qcovar"),
                covar_discrete=SNP_HERIT_CONFIG.get("covar_discrete"),
                pheno_filter=SNP_HERIT_CONFIG.get("pheno_filter"),
                covar_filter=SNP_HERIT_CONFIG.get("covar_filter"),
                loop_covars=SNP_HERIT_CONFIG.get("loop_covars", False),
                random_groups=SNP_HERIT_CONFIG.get("RV"),
                Naive=SNP_HERIT_CONFIG.get("Naive", False),
                std=SNP_HERIT_CONFIG.get("std"),
                k=SNP_HERIT_CONFIG.get("k"),
                RV=SNP_HERIT_CONFIG.get("RV"),
                na_values=SNP_HERIT_CONFIG.get("na_values"),
            ),
        shell:
            """
            mkdir -p "$(dirname {output.estimates})"
            cat >{params.argfile} <<'EOF'
{params.mash_config}
EOF
            python {SCRIPTS_DIR}/run_mash_filtered.py --argfile {params.argfile}
            python {SCRIPTS_DIR}/normalize_mash_herit.py {output.estimates}
            """
