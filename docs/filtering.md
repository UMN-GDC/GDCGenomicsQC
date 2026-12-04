(filtering)=

# Per-source row filtering

GDCGenomicsQC supports **per-source row filtering** for phenotype and covariate
inputs to the heritability (`snpHerit` / MASH) and association (GWAS / TRACTOR /
TRACTORMIX) workflows. A filter is applied **independently to each data
source** before that source is handed to the downstream tool, and every source
produces a report of exactly which filters were requested, applied, or skipped.

Filtering never removes a source and never fails the pipeline because a filter
cannot be applied: filters that cannot be applied are **skipped** (with a
warning) for that source only.

## Filter expression syntax

A filter is a string expression of the form `column<op>value`:

| Expression | Keeps rows where |
|------------|------------------|
| `column==value` | `column` equals `value` |
| `column!=value` | `column` differs from `value` |
| `column>=n` | `column` is greater than or equal to `n` |
| `column<=n` | `column` is less than or equal to `n` |
| `column>n` | `column` is greater than `n` |
| `column<n` | `column` is less than `n` |

Details:

- **Column names** may contain letters, digits, `_`, and `.`. Matching is
  **case-insensitive**; a leading `#` on a header name is ignored; surrounding
  whitespace is trimmed.
- **`value`** may be quoted with single or double quotes; surrounding whitespace
  is trimmed. `==`/`!=` values are compared as strings unless both sides are
  numeric (see below).
- **Numeric vs. string comparison:** if both the cell value and `value` parse as
  numbers, a **numeric** comparison is used (e.g. `age>=18`, `col==1` matches
  `1.0`); otherwise a **string** comparison is used. A missing/empty cell is
  treated as `""`.
- **Single string or list.** Filters may be given as one string or a list of
  strings. Multiple filters are applied **in order**, each to the output of the
  previous one.
- **Malformed expressions are skipped.** An expression that cannot be parsed
  (unsupported operator, missing value, empty column name, ...) is skipped with
  a warning (`unsupported_filter`), not fatal.

## Where filters are configured

| Config key | Section | Applies to |
|------------|---------|------------|
| `pheno_filter` | `snpHerit` | every phenotype source in `snpHerit.pheno` (single path or list) |
| `covar_filter` | `snpHerit` | every covariate source in `snpHerit.covar` (single path or list) |
| `pheno_filter` | `gwas` | `gwas.pheno` |
| `covar_filter` | `gwas` | every qcovar file, **in addition to** per-file `filters` |
| `filters` | `gwas.qcovar[]` | that qcovar file only |
| `filters` | per-qcovar spec (`prepare_gwas_inputs.py --qcovar-spec`) | that qcovar file only |

`pheno_filter` / `covar_filter` accept a single string or a list of strings.
`gwas.qcovar` entries may be plain file paths or mappings with `file`, optional
`columns`, and optional `filters` keys; `filters` may be a string or list.

Example:

```yaml
snpHerit:
    pheno: ["/path/to/pheno1.tsv", "/path/to/pheno2.tsv"]
    covar: "/path/to/covariates.tsv"
    pheno_filter: ["session_id==ses-00A", "age>=18"]
    covar_filter: "site!=excluded"

gwas:
    pheno: "/path/to/phenotype.tsv"
    pheno_filter: ["session_id==ses-00A"]
    covar_filter: ["age>=18"]
    qcovar:
        - file: /path/to/covars.tsv
          columns: [age, sex]
          filters: ["site==1"]
        - /path/to/other_covars.tsv
```

```{note}
`gwas.qcovar[].columns` (explicit covariate **column** selection) is separate
from row filtering. Row filters are the `pheno_filter` / `covar_filter` /
`filters` keys above.
```

## Per-source semantics

Filters are evaluated **per data source**:

- A filter is applied to a given source **only if that source contains the
  referenced column**. If a source does not have the column, the filter is
  **skipped for that source** (`column_not_found`) and the pipeline does **not**
  fail. Column matching is case-insensitive; a leading `#` on a header name is
  ignored.
- **Sources that cannot be parsed as header-bearing tables** (e.g. PLINK
  `.bed`/`.bim`/`.fam`, PARQUET, binary GRM files, unreadable or empty files)
  are **passed through unchanged** with the filter skipped
  (`source_not_filterable`); they are not an error.
- **Unsupported or malformed filter expressions are skipped** (warned),
  `unsupported_filter`, not fatal.
- **Missing filter columns are no longer a hard error.** Previously a missing
  filter column aborted the run (`filter column ... not found in header` /
  `Missing covariate columns...`); now the filter is skipped for that source.
- When at least one filter is applied to a source, a **filtered copy** is
  written (tab-delimited, header preserved, rows padded/truncated to header
  width) and the filtered copy is used downstream; **originals are never
  modified**. If no filter is applied, the original source is used unchanged.
- Filters only remove rows; they do not alter column selection, sample
  intersection, or missing-value handling performed downstream.

### Relevant sources

Filters are evaluated against each source independently. Relevant sources
include:

- `pheno` phenotype file(s) (`snpHerit.pheno`, `gwas.pheno`);
- `covar` covariate file(s) (`snpHerit.covar`);
- `qcovar` quantitative covariate file(s) (`gwas.qcovar`, including per-file
  `filters`);
- the **PC / eigenvec source** (e.g. `internal_pca_plink2.eigenvec`, or
  `snpHerit` `PC` / `gwas.eigenvec`);
- **combined or per-method outputs** — a source may be a single combined table
  or a per-method / per-subset output; each source is filtered independently.

In `snpHerit` / MASH, `pheno` and `covar` may each be a single path or a list;
every entry is filtered separately. The PC/eigenvec source is reported with
role `PC` and passed through unchanged (no filters requested). In GWAS, PCs are
taken from the eigenvec source; `pheno_filter` applies to `gwas.pheno` and
`covar_filter` applies to qcovar files.

## Covariate column selection

Requested covariate **columns** that are not present in the source are skipped,
not fatal:

- **`gwas_tractor` `covarcollist`:** the covariate list is reconciled against
  the phenotype source header; requested columns not present are dropped (with
  a warning on stderr), and the remaining columns are passed as
  `--covarcollist` (`none` if empty). Reconciliation is done by
  `apply_source_filters.py covar-columns`. A per-source report is written to
  `tractor_covar.filter_report.json`.
- **tractormix (`fit_tractormix_null.R`):** requested covariate columns not
  present in the phenotype source are skipped (`message()` on stderr); the
  model uses the intersection. A report is written to
  `<output>.filter_report.txt`.

## Reporting

What was actually used to filter each source is reported two ways:

1. **Human-readable lines on stderr** — per-filter warnings (e.g. skipping a
   filter because a column is not found, or skipping an unsupported filter)
   plus a per-source summary (`source=... rows N->M requested=... applied=...
   skipped=...`, with `applied`/`skipped` detail lines).
2. **Machine-readable per-source JSON report.**

### Per-source JSON fields

Each source entry contains:

| Field | Meaning |
|-------|---------|
| `source` | source label (e.g. `pheno`, `covar <file>`, `pheno:<path>`, `covar:<path>`, `PC:<path>`, `<role>:<path>`) |
| `path` | source file path (`null` if not applicable) |
| `n_rows_in` | rows before filtering (`null` if not filterable / not counted) |
| `n_rows_out` | rows after filtering (`null` if not filterable / not counted) |
| `columns` | header columns of the source (empty if not filterable) |
| `filters_requested` | filters requested for this source |
| `filters_applied` | filters actually applied |
| `filters_skipped` | filters skipped, with `reason` |

`filters_applied` entries contain `filter`, `column`, `operator`, `value`,
`rows_before`, `rows_after` (for covariate-column reconciliation, `column`
only). `filters_skipped` entries contain `filter` (or `column`) and `reason`,
plus `column` / `available_columns` where relevant.

**Skip reasons** (`reason`):

| Reason | Meaning |
|--------|---------|
| `column_not_found` | referenced column not present in this source |
| `unsupported_filter` | expression cannot be parsed / unsupported |
| `source_not_filterable` | source cannot be parsed as a header-bearing table; passed through unchanged |
| `no_filter_requested` | no filter requested for this source |

The JSON report has the shape `{"sources": [...], "summary": "..."}` where
`summary` is the human-readable per-source summary.

### GWAS / TRACTOR / TRACTORMIX (`prepareGwasInputs`)

Rule `prepareGwasInputs` (`workflow/rules/gwas.smk`) runs
`workflow/scripts/prepare_gwas_inputs.py`, which applies `pheno_filter` to
`pheno`, `covar_filter` plus per-qcovar `filters` to each qcovar file, and
writes a per-source JSON report to:

- **`filter_sources.report.json`** in the per-subset GWAS output directory
  (`OUT_DIR/{subset}/<gwas.output_dir>/filter_sources.report.json`;
  `gwas.output_dir` defaults to `04-gwas`), or
- the path given by `--filter-report`.

Sources are labeled `pheno` and `covar <file>`. The same report is emitted for
the TRACTOR (`gwas_tractor`) and TRACTORMIX (`gwas_tractormix`) methods, which
consume `prepareGwasInputs` outputs (`tractor_pheno.tsv`, `gwas_covar.tsv`,
`tractor_pheno.unrelated.tsv`, ...). The human-readable summary is also written
to stderr.

### snpHerit / MASH

Rule `estimateSnpHeritability` (`workflow/rules/snpHerit.smk`) writes a MASH
argfile (`mash_config.json`, or `<out>.json` in external mode) and invokes
`workflow/scripts/run_mash_filtered.py`, which:

- applies `pheno_filter` to **each phenotype source** (role `pheno`) and
  `covar_filter` to **each covariate source** (role `covar`);
- reports the PC/eigenvec source with role `PC` (passed through unchanged);
- writes **filtered copies** under `filtered_sources/` next to the argfile
  (`filtered_sources/pheno/...`, `filtered_sources/covar/...`; `--staging-dir`
  overrides);
- writes a **rewritten argfile** `mash_config.filtered.json`
  (`<mash_config-stem>.filtered.json`; `<out>.filtered.json` in external mode)
  with `pheno`/`covar` pointing at filtered copies;
- **clears `pheno_filter` / `covar_filter`** before invoking MASH;
- writes a per-source JSON report to **`<mash_config>.filter_report.json`**
  (e.g. `mash_config.json.filter_report.json` for `mash_config.json`;
  `--report` overrides) and prints the human-readable summary to stderr;
- invokes `MASH --argfile <rewritten>` (`--mash` selects the executable;
  extra arguments are passed through).

### `gwas_tractor` `covarcollist`

`workflow/rules/gwas_tractor.smk` (`runTractor`) reconciles the covariate
column list against the phenotype source and writes
**`tractor_covar.filter_report.json`** in the per-subset GWAS output directory.
Requested covariate columns not present in the source are skipped, not fatal.

### tractormix (`fit_tractormix_null.R`)

`workflow/rules/gwas_tractormix.smk` (`fitTractorMixNull`) runs
`workflow/scripts/fit_tractormix_null.R`, which reconciles requested covariate
columns against the phenotype source, emits `message()` on stderr, and writes
**`<output>.filter_report.txt`** (e.g. `tractormix.null.rds.filter_report.txt`)
with `source=`, `requested=`, `applied=`, `skipped=` lines. Requested
covariate columns not present are skipped, not fatal.

## Implementation

- `workflow/scripts/source_filters.py` — shared filtering core: `apply_filters`,
  `filter_source_file`, `reconcile_covar_columns`, `write_report`,
  `summarize_report`; skip-reason constants `column_not_found`,
  `unsupported_filter`, `source_not_filterable`, `no_filter_requested`.
- `workflow/scripts/prepare_gwas_inputs.py` — GWAS/TRACTOR/TRACTORMIX input
  preparation; `--pheno-filter`, `--covar-filter`, `--qcovar-spec` (`filters`),
  `--filter-report`.
- `workflow/scripts/run_mash_filtered.py` — snpHerit/MASH per-source filtering
  wrapper; `--argfile`, `--mash`, `--report`, `--staging-dir`.
- `workflow/scripts/apply_source_filters.py` — CLI; `covar-columns`
  subcommand (`--columns-file`, `--pheno-file`, `--report`).
- `workflow/scripts/fit_tractormix_null.R` — tractormix null model; covariate
  reconciliation + `<output>.filter_report.txt`.
- `workflow/rules/snpHerit.smk` — `snpHerit.pheno_filter` / `snpHerit.covar_filter`
  wiring; `mash_config.json`.
- `workflow/rules/gwas.smk` — `gwas.pheno_filter` / `gwas.covar_filter` /
  `gwas.qcovar[].filters`; `prepareGwasInputs`; `filter_sources.report.json`.
- `workflow/rules/gwas_tractor.smk` — `gwas_tractor` `covarcollist`
  reconciliation; `tractor_covar.filter_report.json`.
- `workflow/rules/gwas_tractormix.smk` — `fitTractorMixNull` wiring.

See also [](tutorial_heritability.md) for snpHerit configuration and
[](reference_output_formats.md) for output file formats.
