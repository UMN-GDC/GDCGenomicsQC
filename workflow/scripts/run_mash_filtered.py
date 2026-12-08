#!/usr/bin/env python3
"""Run MASH on per-source-filtered inputs.

Reads a MASH argfile JSON, applies ``pheno_filter`` to each phenotype source
and ``covar_filter`` to each covariate source, skipping any filter whose column
is not present in a given source (never failing). Filtered copies are staged,
``pheno_filter``/``covar_filter`` are cleared, a per-source JSON report is
written, and MASH is invoked on the rewritten argfile.
"""

import argparse
import json
import subprocess
import sys
from pathlib import Path

import source_filters

PHENO = "pheno"
COVAR = "covar"
PC = "PC"


def _as_list(value):
    if value is None:
        return []
    if isinstance(value, list):
        return value
    return [value]


def _passthrough_report(role, path, requested, reason):
    return {
        "source": f"{role}:{path}",
        "role": role,
        "path": str(path),
        "n_rows_in": None,
        "n_rows_out": None,
        "columns": [],
        "filters_requested": [str(f) for f in requested],
        "filters_applied": [],
        "filters_skipped": [{"filter": str(f), "reason": reason} for f in requested],
    }


def _filter_source(role, src, filters, staging_dir, tag):
    src_str = str(src)
    requested = [str(f) for f in _as_list(filters or [])]
    if not requested:
        rep = _passthrough_report(role, src_str, requested, source_filters.NO_FILTER_REQUESTED)
        rep["role"] = role
        return src_str, rep
    out_name = Path(src_str).name
    staged = staging_dir / role / f"{tag}_{out_name}"
    out_path, report = source_filters.filter_source_file(
        src_str, staged, requested, source_label=f"{role}:{src_str}", stream=sys.stderr
    )
    report["role"] = role
    return str(out_path), report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--argfile", required=True, help="MASH argfile JSON")
    parser.add_argument("--mash", default="MASH", help="MASH executable")
    parser.add_argument("--report", default=None, help="Per-source filter report JSON output")
    parser.add_argument("--staging-dir", default=None, help="Directory for filtered source copies")
    args, extra = parser.parse_known_args()

    argfile = Path(args.argfile)
    with open(argfile, encoding="utf-8") as handle:
        cfg = json.load(handle)

    argfile_dir = argfile.parent
    staging_dir = Path(args.staging_dir) if args.staging_dir else argfile_dir / "filtered_sources"
    staging_dir.mkdir(parents=True, exist_ok=True)
    report_path = Path(args.report) if args.report else argfile.with_name(argfile.name + ".filter_report.json")

    pheno_filter = cfg.get("pheno_filter")
    covar_filter = cfg.get("covar_filter")

    reports = []

    pheno = _as_list(cfg.get("pheno"))
    new_pheno = []
    for i, src in enumerate(pheno):
        out, rep = _filter_source(PHENO, src, pheno_filter, staging_dir, i)
        new_pheno.append(out)
        reports.append(rep)
    if pheno:
        cfg["pheno"] = new_pheno if isinstance(cfg.get("pheno"), list) else new_pheno[0]

    covar_value = cfg.get("covar")
    covar_list = _as_list(covar_value)
    new_covar = []
    for i, src in enumerate(covar_list):
        out, rep = _filter_source(COVAR, src, covar_filter, staging_dir, i)
        new_covar.append(out)
        reports.append(rep)
    if covar_value is not None:
        if isinstance(covar_value, list):
            cfg["covar"] = new_covar
        elif new_covar:
            cfg["covar"] = new_covar[0]

    pc_value = cfg.get(PC)
    if pc_value:
        rep = _passthrough_report(PC, pc_value, [], source_filters.NO_FILTER_REQUESTED)
        rep["role"] = PC
        reports.append(rep)

    cfg.pop("pheno_filter", None)
    cfg.pop("covar_filter", None)

    rewritten = argfile.with_name(argfile.stem + ".filtered.json")
    with open(rewritten, "w", encoding="utf-8") as handle:
        json.dump(cfg, handle, indent=2)

    source_filters.write_report(report_path, reports, stream=sys.stderr)
    sys.stderr.write(f"Wrote per-source filter report: {report_path}\n")
    sys.stderr.write(f"Wrote rewritten MASH argfile: {rewritten}\n")

    cmd = [args.mash, "--argfile", str(rewritten), *extra]
    subprocess.run(cmd, check=True)


if __name__ == "__main__":
    main()
