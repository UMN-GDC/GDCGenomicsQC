#!/usr/bin/env python3
"""Normalize the CSV written by MASH so it always exposes ``h2`` and ``SE``.

MASH's AdjHE/AdjHE-RE estimator returns the sampling variance of the estimate
as ``var(h2)`` rather than a standard error, and some methods use different
column spellings (``Pheno``/``pheno``, ``SE``/``SD``).  Downstream code and the
documented ``herit.csv`` contract expect ``h2`` and ``SE`` columns, so this
script rewrites the file in place, adding ``SE = sqrt(var(h2))`` when needed
and leaving all other columns untouched.

Usage:
    normalize_mash_herit.py <herit.csv> [--ancestry full]
"""

import argparse
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def _find_column(df, candidates):
    """Return the actual column name matching one of *candidates* (case-insensitive)."""
    for candidate in candidates:
        if candidate in df.columns:
            return candidate
    lookup = {str(c).strip().lower(): c for c in df.columns}
    for candidate in candidates:
        match = lookup.get(candidate.lower())
        if match is not None:
            return match
    return None


def _read_output(path):
    if path.exists():
        return path
    # MASH appends .csv to the configured --out prefix.
    candidate = path.with_suffix(".csv")
    if candidate.exists():
        return candidate
    raise FileNotFoundError(f"MASH output not found: {path} (or {candidate})")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", help="herit.csv output path written by MASH")
    parser.add_argument(
        "--ancestry",
        default=None,
        help="Optional ancestry/subset label to add as the first column",
    )
    args = parser.parse_args()

    path = _read_output(Path(args.path))
    try:
        df = pd.read_csv(path)
    except pd.errors.EmptyDataError:
        sys.exit(f"ERROR: MASH output is empty: {path}")
    if df.empty:
        sys.exit(f"ERROR: MASH output is empty: {path}")

    h2_col = _find_column(df, ["h2", "h2_est", "Est", "Estimate"])
    if h2_col is None:
        sys.exit(
            "ERROR: MASH output has no h2 column. Columns present: "
            + ", ".join(map(str, df.columns))
        )
    if h2_col != "h2":
        df = df.rename(columns={h2_col: "h2"})

    se_col = _find_column(df, ["SE", "se_h2", "StdErr", "Std.Err.", "std_error"])
    if se_col is None:
        var_col = _find_column(df, ["var(h2)", "var_h2", "Var", "variance"])
        sd_col = _find_column(df, ["SD", "sd"])
        if var_col is not None:
            df["SE"] = np.sqrt(pd.to_numeric(df[var_col], errors="coerce"))
        elif sd_col is not None:
            df["SE"] = pd.to_numeric(df[sd_col], errors="coerce")
        else:
            sys.exit(
                "ERROR: MASH output has neither SE nor var(h2)/SD. Columns "
                "present: " + ", ".join(map(str, df.columns))
            )
    elif se_col != "SE":
        df = df.rename(columns={se_col: "SE"})

    pheno_col = _find_column(df, ["Phenotype", "Pheno", "pheno"])
    if pheno_col is not None and pheno_col != "Phenotype":
        df = df.rename(columns={pheno_col: "Phenotype"})
    # MASH writes the same phenotype twice (outer ``Pheno`` + estimator
    # ``pheno``); drop the now-redundant lower-case copy.
    if "Phenotype" in df.columns and "pheno" in df.columns:
        df = df.drop(columns=["pheno"])

    method_col = _find_column(df, ["Method", "method"])
    if method_col is not None and method_col != "Method":
        df = df.rename(columns={method_col: "Method"})

    if args.ancestry and "Ancestry" not in df.columns:
        df.insert(0, "Ancestry", args.ancestry)

    leading = [c for c in ["Ancestry", "Phenotype", "h2", "SE"] if c in df.columns]
    df = df[leading + [c for c in df.columns if c not in leading]]

    tmp = path.with_name(path.name + ".tmp")
    df.to_csv(tmp, index=False)
    os.replace(tmp, path)
    print(f"Normalized MASH output: {path}", file=sys.stderr)
    print(f"Columns: {', '.join(map(str, df.columns))}", file=sys.stderr)


if __name__ == "__main__":
    main()
