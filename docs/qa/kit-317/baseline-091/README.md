# KIT-317 baseline store: the 0.9.1 counted runs (slot S16)

Durable store of the 0.9.1 counted-run baseline, per finding A2-04 of
`tickets/kit/audits/AUDIT-KIT-317-plan-20261205.md` (Addendum 2) and the "Durable store (A2-04)" paragraph of
`tickets/kit/KIT-317.md` (section 9; slot S16, section 11; ledger VAL-585 for the plan state). GitHub Actions
artifacts expire after 30 days (about 2027-01-02), and the Actions cache is not a store, so the aggregate and
identity files that the 0.9.2 comparison and `blind-compare` need are committed here, before the L0 send.

## Runs (repository APAF-bioinformatics/MultiScholaR)

| Request | Run id | Package commit |
|---|---|---|
| r1a DIA | 47175225372 | 9df15aeb5 |
| r1b limpa | 47175231472 | 9df15aeb5 |
| r2 LFQ and TMT (TMT cells only; Cox and IonStar scripts failed here) | 47175237252 | 9df15aeb5 |
| r3 TMT tech | 47175242872 | 9df15aeb5 |
| r4a Quartet balanced pairs | 47175248968 | 9df15aeb5 |
| r4b Quartet batch | 47175255274 | 9df15aeb5 |
| r5a airway and SEQC | 47175260779 | 9df15aeb5 |
| r5b Schurch | 47175266220 | 9df15aeb5 |
| r6a metabolomics a15 c0 | 47175272898 | 9df15aeb5 |
| r6b metabolomics h | 47175278604 | 9df15aeb5 |
| r6c metabolomics c2 | 47175284294 | 9df15aeb5 |
| r7 lipidomics s0 s1 | 47175291193 | 9df15aeb5 |
| r8 lipidomics s2 s3 | 47175297322 | 9df15aeb5 |
| r9 lipidomics full | 47175302885 | 9df15aeb5 |
| r2 re-send 4 (Cox and IonStar) | 47262590376 | 1e223c96b |

Not downloaded: the failed r2 re-send 1 (47207650076, no cell, no score table), the plan-failed re-send 3
(47262359959), the fetch-check (47259600531) and all pre-counted sealed, redo and lifecycle runs.

## Files copied (aggregates, counts and hashes only)

The artifacts `scripts` and `results` hold identical copies of every cell file (checked: 6,894 of 6,894 files
byte-identical), so the files are copied once, from `scripts`. Layout: `<run id>/<script no.>/<unit>/<file>` for
per-unit files and `<run id>/<script no.>/<file>` for per-run files.

Per unit (per cell: option, variant, design):
- `records-summary.tsv`: per-cell fingerprint (`pre_sha256`), `matrix_pre_sha256`, outcome.
- `pre-ruv-parts.tsv`: name and sha256 of each pre-RUV part.
- `controls-record.tsv`: matched count, share and `list_sha256` of the supplied controls list (hash only).
- `controls-app-count.tsv`: counts of listed and found controls.
- `da-counts.tsv`: per-contrast tested and called counts.
- `matrix-vs-pre.tsv`, `schema-check.tsv`: count and flag tables (schema and identity checks).

Per run (scored aggregate tables, one row per measure, cell, contrast and bin, never per feature):
- `metrics.tsv` (columns run, set, unit, level, option, variant, design, measure, assay, contrast, detail, value, status).
- `set-summary.tsv` (median and interval across units) where the run has one.

`manifest.tsv` lists run id, artifact, source path, destination path, bytes and sha256 of every copied file;
`SHA256SUMS` covers every file of this folder except itself.

## Left out, on purpose

- `controls-mapping.tsv` (one row per control feature identifier) and `controls-unmatched.tsv` (names of unmatched
  control compounds): feature-level.
- Every DA table, matrix, `record.json`, `analysis-record.json` and `analysis-record.withheld.txt` (not listed in S16;
  may carry feature-level content), `console.log`, `console-tail.txt`, logs.
- `contrast-labels.tsv`, `cells.tsv`, `checks.tsv`, `truth-coverage.tsv`, `scorer-wiring.tsv`, `journey-seconds.tsv`,
  `exemplar.tsv`, `agreement.tsv`, `pair-*.tsv`, `ks-level.tsv` and other run diagnostics: not in the S16 list.
- Nothing feature-level for Quartet; nothing from `data/benchmark/`.
- No `metrics.tsv` of runs 47207650076 and 47262359959 (no result).

The same rule applies to `docs/qa/kit-317/results-092/` (0.9.2 aggregates, within 7 days of each counted run).
