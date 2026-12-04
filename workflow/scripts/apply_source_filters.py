#!/usr/bin/env python3
"""Filtering helpers exposed as a command-line tool."""

import argparse
import sys

import source_filters


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    cov = sub.add_parser(
        "covar-columns",
        help="Emit comma list of requested covariate columns present in a pheno source",
    )
    cov.add_argument("--columns-file", required=True)
    cov.add_argument("--pheno-file", required=True)
    cov.add_argument("--report", default=None)

    args = parser.parse_args()

    if args.command == "covar-columns":
        kept, report = source_filters.reconcile_covar_columns(
            args.columns_file, args.pheno_file, stream=sys.stderr
        )
        source_filters.write_report(args.report, [report], stream=sys.stderr)
        sys.stdout.write((",".join(kept) if kept else "none") + "\n")


if __name__ == "__main__":
    main()
