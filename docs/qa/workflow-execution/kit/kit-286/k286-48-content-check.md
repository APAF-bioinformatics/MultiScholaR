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

## Coordinator's ruling on the budget (2026-12-02) and the pin check (stop)

Ruling: option 1 as a separate merge-check line (the J series stays closed at 670.1 of 700, not reopened); the line covers the CK-04 chains (J1 V4 DIA, J1 V4DL,
V4L, J3 V4, V5a, V4DL, V5aDL, J3's completion) and the declared K286-71 check; expected about 245 job-minutes (16.3 core-hours), ceiling 320 (21.3). Coverage of
the other chains that reach the correlation step (V0 to V3, V6, V7, V5, V5DL): the reasoning is the ABSOLUTE bound (AUDIT-KIT-286-merge-20261202, M-05), not the ordering of
the chains: the repair adds one copy of the step's files, a few MB to tens of MB, against the 900 s rule; even the longest recorded in-process correlation step (V6, 11.2 s
on the 9V74; V6's protein table is larger than V4's, so the chains do not order by size) is about 80 times below 900 s. An INFERENCE; the paired check (predictions-paired.md)
measures the repair's cost directly on one CPU. If any re-run row moves materially (step time or peak more than 10% above its recorded value): stop and report. Condition before sending: the pins are tree-identical.

Pin check (GitHub API, commit objects), 2026-12-02:
- fast_limpa_dpc 0ad8c527 and 1e0c919a: commit tree 96ea6f49487c5b471eb65f5e844f7508d53b2fb9 for both. Identical.
- fast_duckdb d4e7c4e0 commit tree 886d114f..., b757f100 commit tree 3dca7cf4...: DIFFERENT. The package subtree `fastduckdb/` also differs (db9e1e78 against c23e7b77).
  Compare d4e7c4e0...b757f100: 4 commits ahead, 8 files: .gitignore, .zenodo.json (added), CITATION.cff (added), README.md, `fastduckdb/DESCRIPTION` (1 line), `fastduckdb/NEWS.md`
  (+16 -1), references.md, scripts/zenodo_deposit.py (added). No file under `fastduckdb/R` or `fastduckdb/src` appears in the list, but the trees are not identical.
Per the ruling, no request was sent; reported to the coordinator.

## Pin ruling (coordinator, 2026-12-02) and the merge-check line

fastduckdb d4e7c4e0 against b757f100: code-identical by subtree hashes (R dcba9f32, src 14fb0809, NAMESPACE eeb2962d, inst 00cb34a5, man 31ed0e93, tests a5b8e21a,
tools f2a3fbc2, vignettes 2eef16dc identical, read by the coordinator with the git/trees API); `fastduckdb/DESCRIPTION` (1 line) and `NEWS.md` differ, plus repository
metadata outside the package; the run installs b757f100. fastlimpadpc 0ad8c527 and 1e0c919a: identical commit trees (above). The coordinator's ruling: go ahead.

The merge-check line (runs.tsv, MERGE-CHECK rows): the J series stays closed at 670.1 of 700; this line is separate; expected about 245 job-minutes (16.3 core-hours),
ceiling 320 (21.3 core-hours). Predictions: `predictions-mc.md`.

## Second staging merge (KIT-301, 2e9b333b) and the KIT-301 delta (M-01, M-02)

Merge commit of staging 2e9b333b into kit-286 (conflicts: `NEWS.md`, both sides kept; `docs/methods-decision-ledger.md`, VAL-483 stays between VAL-482 and VAL-484, status
cell final). K286-71 diff check repeated: `git diff 2e9b333b HEAD -- R src DESCRIPTION NAMESPACE inst tools packaging tests` = kit-286's five R files and its two test files, nothing else.
KIT-301's delta on the R paths (`git diff 8e563ccf 2e9b333b`): new `R/func_general_ruviiic_nipals.R`; `func_prot_s4_norm_methods.R` (the protein `ruvIII_C_Varying` takes the R-level
NIPALS-fill path when `ruvIIICNeedsFill`, otherwise the compiled routine as before), `func_pept_s4_norm_methods.R`, `func_lipid_s4_ruv_methods.R`, `func_metab_s4_ruv_methods.R`;
DESCRIPTION (1 line); test `test-kit301-ruv-missing-fill.R`. On KIT-286's chains only the default-RUV DIA `normalization-ruv` step can reach the changed branch (DIA_LIMPA's
covariates step and the skip-mode chains cannot). By reading the simulated stores are complete at that step; ruled (b) by the coordinator: the observable of run
`kit286-ruv-88e2b1b3` (predictions-ruv.md), result below when recorded.
