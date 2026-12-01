# KIT-286 merge: K286-48 content check (2026-12-02)

Merged: `origin/v0.9-staging` 8e563ccf (KIT-285 merged, kit-285 b7eea337) into kit-286 e74b90f5; merge commit 4a84b263 (a merge, not a rebase).
Conflicts: `NEWS.md` (both entries kept, kit-286's first, then staging's Windows correlation-filter entry); `docs/methods-decision-ledger.md` merged
without a textual conflict but kit-286's row sat in the middle of the table as `VAL-<merge-286>`: moved after the last VAL row (VAL-482) as `VAL-483`
(5 cells; VAL-479 and VAL-480 stay reserved by kit-295, VAL-481 and VAL-482 are staging's). `src/kit285_x87_win.c` was deleted on the staging side (clean).

## K286-71 diff check (passes)

`git diff 8e563ccf 4a84b263 -- R src DESCRIPTION NAMESPACE inst tools packaging` = kit-286's own five R files and nothing else:
`func_prot_annotation_uniprot_full_helpers.R`, `func_prot_qc_filtering_progress_helpers.R`, `utils_workflow_dia_relational_rollup.R`,
`utils_workflow_dia_state.R`, `utils_workflow_saved_table_codec.R`. Tests: only `test-kit286-dia-size-ceiling.R` and `test-kit286-qvalue-result.R`.

## KIT-285's delta against what J0 to J3 measured

K286-48 compares with kit-285 58780472. `git diff --stat 58780472 b7eea337` is 1,516 files, most of it the staging merges inside kit-285 and records
(kit-279, kit-290, kit-293, kit-294 and others); kit-286 already held the staging part of those (staging 12f6b865). The delta that matters is what the merge
changed on the measured tree, `git diff e74b90f5 4a84b263` (outside `docs/qa`, tickets): 22 files, listed below. The CK-04 ruling counts the
`publishDIAReferenceCorrelation` repair and 86d0aaac as KIT-285's delta.

| File | KIT-285 / staging origin | On KIT-286's measured paths? | Rows |
|---|---|---|---|
| `R/utils_workflow_dia_products.R` (`publishDIAReferenceCorrelation` in `withWorkflowShortStaging`, :2101-2123) | KIT-285 repair 9cdd73b1 (a product change after 58780472) | ON: step "correlation" of every 15-step DIA chain and of the DIA_LIMPA chains (step 8), in process and on the plain launcher | V4, V4DL (J1); V4L, V1 (combined request); V5a, V4, DIA_LIMPA (J3); named by CK-04: V4, V4L, V5a chains and J3's completion. Also reached, by reading, by the other 15-step chains: V0, V1, V2, V3, V6, V7 (J1) and V5, V5DL (J2); the ruling does not name them |
| `DESCRIPTION`, `packaging/r/install-library.R` (pins fastduckdb d4e7c4e0 to b757f100, fastlimpadpc 0ad8c527 to 1e0c919a) | KIT-285 re-pin (VAL-478); VAL-463 | ON (the installed dependency of every native row), by text tree-identical (install-library.R comment: fastduckdb/ code and tests equal d4e7c4e0; VAL-463: same trees); not verified here | all rows; the new run installs the head's pins |
| `src/Makevars`, `src/init.c`, `src/kit285_x87_win.c` (x87 test entry removed) | KIT-285 | OFF (a Windows-only test object; empty on Linux) | none |
| `R/utils_omic_gui_config.R` | KIT-294 (staging; lipid and metabolomics RUV default) | OFF (lipidomics and metabolomics only) | none |
| `tests/testthat/test-kit276-ruv-superseded.R` (86d0aaac) | KIT-285 (test fix) | test only | none (KIT-276's subject is not touched by kit-286) |
| `tests/testthat/test-workflow-figure-paths.R` | KIT-285 (test of the repair) | test only | covers the repair's unit level |
| `tests/testthat/test-omic-gui-config.R`, `test-kit294-lipid-metab-ruv-default.R` | KIT-294 | test only | `test-omic-gui-config.R` is a dependent of kit-286's J4 list |
| `tests/testthat/helper-e2e-browser.R`, `helper-gui-entry.R`, `test-e2e-proteomics-enrichment.R` | KIT-285 (Windows lanes) | OFF (e2e helpers, not run by the chains) | none |
| `packaging/verify/*` (`check-dia-query.R`, `check-internal.R`, `run-e2e.R`, `run-lanes.R`, `compare-diag.py`) | KIT-285 | OFF (installer verification) | none |
| `.github/workflows/distributable.yml` | KIT-285 | OFF | none |
| `NEWS.md`, `docs/methods-decision-ledger.md`, records | text | OFF | none |

Reading of the result: K286-48's condition (only the x87 removal and a tree-identical re-pin) is not literally met. The repair is on the measured chains;
by reading it changes no value on Linux and adds one copy of the step's files (CK-04). Per the coordinator's CK-04 ruling nothing is amended on inference:
the correlation-step rows re-run in KIT-286's merge test.

## Budget for the CK-04 re-run (stop and report)

Series ceiling 700 job-minutes; spent 670.1 (runs.tsv, after J4); remaining 29.9. The post-merge check declared under K286-71 (one shard, five files,
no R CMD check) is itself declared at 25 job-minutes.

The rows cannot be re-run in a part of a chain: `chain.R` has `stop_after` but no resume, so every chain runs from the Q-value step. Recorded cost of the
chains the ruling names (sum of recorded wall seconds per chain, from `j1/`, `j3/`, `comb/` chain-steps.tsv):

| Row | Recorded wall (job-minutes) |
|---|---|
| J1 V4 DIA chain (15 steps) | 21.4 |
| J1 V4DL DIA_LIMPA chain (10 steps) | 26.8 |
| combined request V4L chain (15 steps) | 16.6 |
| J3 V4 DIA managed | 30.5 |
| J3 V5a DIA managed | 38.5 |
| J3 V4DL managed | 36.9 |
| J3 V5aDL managed | 49.6 |
| Sum of the seven chains | 220.3 |

J3 as recorded cost 177.0 job-minutes (run 46503832779), J1 122.9 (of which the V4 chains are about 48), the combined request 36.2 (of which V4L about 17).
The re-run of the named rows is about 220 to 245 job-minutes before the post-merge check's 25; the series would reach about 915 to 940 of 700. The 29.9
left covers the declared post-merge check (25) and nothing of the CK-04 rows. No run was sent. A decision is needed from the coordinator: raise the series
ceiling for the CK-04 re-run (and by how much), or narrow the rows (for example the V4 DIA chain and the V4L chain only, about 38 job-minutes, with J3's
completion judged on a different row), or amend K286-48 after all.
