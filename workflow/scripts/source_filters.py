"""Per-source row filtering shared across association methods.

Filters are expressions like ``column==value``, ``column!=value``, ``age>=18``
applied to a data source. A filter is applied to a source only when that
source actually contains the referenced column; otherwise the filter is
*skipped* for that source (never an error) and recorded. Every source produces
a report describing exactly which filters were requested, applied, or skipped.
"""

import json
import os
import re
import sys


def _as_list(value):
    if value is None:
        return []
    if isinstance(value, list):
        return value
    return [value]

FILTER_RE = re.compile(r"\s*([A-Za-z0-9_.]+)\s*(==|!=|>=|<=|>|<)\s*(.+?)\s*")

COLUMN_NOT_FOUND = "column_not_found"
UNSUPPORTED_FILTER = "unsupported_filter"
SOURCE_NOT_FILTERABLE = "source_not_filterable"
NO_FILTER_REQUESTED = "no_filter_requested"


def split_line(line):
    return line.rstrip("\n").rstrip("\r").split("\t") if "\t" in line else line.split()


def read_table(path):
    with open(path, encoding="utf-8") as handle:
        lines = [line for line in handle if line.strip()]
    if not lines:
        raise ValueError(f"Empty table: {path}")
    header = [h.lstrip("#").strip() for h in split_line(lines[0])]
    rows = [split_line(line) for line in lines[1:]]
    return header, rows


def parse_filter(expression):
    match = FILTER_RE.fullmatch(str(expression))
    if not match:
        return None
    column, operator, expected = match.groups()
    return column, operator, expected.strip().strip("\"'")


def _compare(operator, left, right):
    if operator == "==":
        return left == right
    if operator == "!=":
        return left != right
    if operator == ">=":
        return left >= right
    if operator == "<=":
        return left <= right
    if operator == ">":
        return left > right
    return left < right


def _warn(message, stream=None):
    (stream or sys.stderr).write(message.rstrip("\n") + "\n")


def _num(value):
    try:
        return float(value)
    except (ValueError, TypeError):
        return None


def apply_filters(header, rows, filters, source_label, source_path=None, stream=None):
    """Apply row filters to a single source; skip filters on missing columns.

    Returns ``(filtered_rows, report)``. ``report`` records per-source usage.
    """
    raw_header = [h.lstrip("#").strip() for h in header]
    lowered = [h.strip().lower() for h in raw_header]
    requested = [str(f) for f in _as_list(filters or [])]
    report = {
        "source": str(source_label),
        "path": None if source_path is None else str(source_path),
        "n_rows_in": len(rows),
        "n_rows_out": len(rows),
        "columns": raw_header,
        "filters_requested": requested,
        "filters_applied": [],
        "filters_skipped": [],
    }
    out = list(rows)
    for expression in requested:
        parsed = parse_filter(expression)
        if parsed is None:
            report["filters_skipped"].append(
                {"filter": expression, "reason": UNSUPPORTED_FILTER}
            )
            _warn(
                f"[{source_label}] skipping unsupported filter '{expression}'",
                stream,
            )
            continue
        column, operator, expected = parsed
        key = column.strip().lower()
        if key not in lowered:
            report["filters_skipped"].append(
                {
                    "filter": expression,
                    "column": column,
                    "reason": COLUMN_NOT_FOUND,
                    "available_columns": raw_header,
                }
            )
            _warn(
                f"[{source_label}] skipping filter '{expression}': "
                f"column '{column}' not found; available columns: "
                f"{', '.join(raw_header) or '(none)'}",
                stream,
            )
            continue
        idx = lowered.index(key)
        expected_num = _num(expected)
        before = len(out)

        def keep(row, idx=idx, operator=operator, expected=expected, expected_num=expected_num):
            value = row[idx] if idx < len(row) else ""
            value_num = _num(value)
            if value_num is not None and expected_num is not None:
                left, right = value_num, expected_num
            else:
                left, right = value.strip(), expected
            return _compare(operator, left, right)

        out = [row for row in out if keep(row)]
        after = len(out)
        report["filters_applied"].append(
            {
                "filter": expression,
                "column": raw_header[idx],
                "operator": operator,
                "value": expected,
                "rows_before": before,
                "rows_after": after,
            }
        )
    report["n_rows_out"] = len(out)
    return out, report


def filter_source_file(in_path, out_path, filters, source_label=None, stream=None):
    """Filter a delimited table file; write a filtered copy only if any filter applied.

    Returns ``(out_path_used, report)``. Sources that cannot be parsed as a
    header-bearing delimited table are passed through unchanged with a
    ``source_not_filterable`` skipped record instead of failing.
    """
    source_label = str(source_label or in_path)
    requested = [str(f) for f in _as_list(filters or [])]
    if not requested:
        return in_path, {
            "source": source_label,
            "path": str(in_path),
            "n_rows_in": None,
            "n_rows_out": None,
            "columns": [],
            "filters_requested": [],
            "filters_applied": [],
            "filters_skipped": [],
        }
    try:
        header, rows = read_table(in_path)
    except (OSError, UnicodeDecodeError, ValueError) as exc:
        _warn(
            f"[{source_label}] cannot read source for filtering "
            f"({exc}); skipping all filters for this source",
            stream,
        )
        return in_path, {
            "source": source_label,
            "path": str(in_path),
            "n_rows_in": None,
            "n_rows_out": None,
            "columns": [],
            "filters_requested": requested,
            "filters_applied": [],
            "filters_skipped": [
                {"filter": f, "reason": SOURCE_NOT_FILTERABLE} for f in requested
            ],
        }
    filtered, report = apply_filters(
        header, rows, requested, source_label, in_path, stream
    )
    if not report["filters_applied"]:
        return in_path, report
    os.makedirs(os.path.dirname(str(out_path)) or ".", exist_ok=True)
    delimiter = "\t"
    with open(out_path, "w", encoding="utf-8") as handle:
        handle.write(delimiter.join(header) + "\n")
        for row in filtered:
            padded = list(row) + [""] * (len(header) - len(row))
            handle.write(delimiter.join(padded[: len(header)]) + "\n")
    report["filtered_path"] = str(out_path)
    return out_path, report


def reconcile_covar_columns(columns_file, pheno_file, stream=None):
    """Keep only requested covariate columns actually present in the pheno source.

    Columns not present in the source are skipped (not an error); a per-source
    report listing requested/applied/skipped columns is returned.
    """
    requested = []
    with open(columns_file, encoding="utf-8") as handle:
        for line in handle:
            name = line.strip()
            if name and name.lower() != "none":
                requested.append(name)
    available = []
    try:
        header, _ = read_table(pheno_file)
        available = [h for h in header]
    except (OSError, UnicodeDecodeError, ValueError):
        available = []
    available_lower = {h.strip().lower() for h in available}
    report = {
        "source": str(pheno_file),
        "columns_file": str(columns_file),
        "path": str(pheno_file),
        "n_rows_in": None,
        "n_rows_out": None,
        "columns": available,
        "filters_requested": requested,
        "filters_applied": [],
        "filters_skipped": [],
    }
    kept = []
    if available_lower:
        for name in requested:
            if name.strip().lower() in available_lower:
                kept.append(name)
                report["filters_applied"].append({"column": name})
            else:
                report["filters_skipped"].append(
                    {"column": name, "reason": COLUMN_NOT_FOUND, "available_columns": available}
                )
                _warn(
                    f"[{pheno_file}] skipping covariate column '{name}': "
                    "not found in source; available columns: "
                    + (", ".join(available) or "(none)"),
                    stream,
                )
    else:
        kept = list(requested)
    return kept, report


def summarize_report(reports):
    lines = []
    for rep in reports:
        src = rep.get("source", "?")
        applied = rep.get("filters_applied", [])
        skipped = rep.get("filters_skipped", [])
        requested = rep.get("filters_requested", [])
        n_in = rep.get("n_rows_in")
        n_out = rep.get("n_rows_out")
        counts = "" if n_in is None else f" rows {n_in}->{n_out}"
        lines.append(f"source={src}{counts} requested={len(requested)} applied={len(applied)} skipped={len(skipped)}")
        for a in applied:
            label = a.get("filter", a.get("column"))
            if "rows_before" in a:
                lines.append(f"  applied {label} (rows {a['rows_before']}->{a['rows_after']})")
            else:
                lines.append(f"  applied {label}")
        for s in skipped:
            lines.append(f"  skipped {s.get('filter', s.get('column'))} reason={s.get('reason')}")
    return "\n".join(lines)


def write_report(path, reports, stream=None):
    if not path:
        return
    payload = {"sources": reports, "summary": summarize_report(reports)}
    parent = os.path.dirname(str(path))
    if parent and not os.path.exists(parent):
        os.makedirs(parent, exist_ok=True)
    with open(path, "w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2)
    if stream is not None:
        stream.write(summarize_report(reports).rstrip("\n") + "\n")
