# KIT-288 outcome: the transcriptomics interactive volcano table has no blank GeneID column

Status: implemented on branch `kit-288-289` (commit "KIT-288: ..."), verified by one combined run with KIT-289 (below).
Plan audit applied: `tickets/kit/audits/AUDIT-KIT-288-289-plan-20261130.md` (F288-01 to F288-07), ticket r1.1.

## What changed
- `R/func_trx_publication.R`, `trxGlimmaInputs`: `display_columns = c("GeneName", "DisplaySymbol")` (was with `GeneID`); roxygen
  clause added (F288-07a: the notebook, rmd:684, still has the old list until the harness revision). `anno` is unchanged
  (its fingerprinted product `glimma_anno_aligned` does not move).
- `R/mod_omic_da.R:218-220`: comment only; the sentence about the `GeneID` column now says it did so until KIT-288.
- `tests/testthat/test-trx-publication.R`: `:152` edited (the one declared expectation change:
  `c("GeneName", "DisplaySymbol")`); new self-contained tests N1 to N4 (N4 = F288-04: a `DGELRT` stand-in, the widget's `cols`
  equal the five names and each is a column of the widget's table).
- Not touched: the notebook `dev/distributable/plans/transcriptomics_workflow.rmd`, everything under `tools/profiling/`, the
  `trxAnnotateDe` table, the report, the exports, the sandbox. The hover label also loses the blank entry (F288-05); Glimma's
  "Save Data" CSV is unchanged.
- No Rd file carries the function (`@noRd`); NEWS.md: one line under Fixes (draft, the owner's wording).

## Evidence (records in this folder; one combined run with KIT-289)
- R1 (run 46378573963, `r1/`): the tests-only commit alone: `test-trx-publication.R` 96 passed / 87 failed (base 92/82). `:152`
  and N1, N2, N4 (two expectations) fail by value with "GeneID" in the actual; N3 (five expectations) passes; the 82 standing
  failures are unchanged.
- R2 (run 46380239993, `r2/`, per-file table `r2-compare.tsv`): base = tests-only commit, head = both fixes.
  `test-trx-publication.R` 96/87 -> 101/82 as predicted (the tool labels it `message-changed`, the prediction said
  `count-changed`: the counts and the fixed rows are the predicted ones; the label is the tool's, not a different change).
  `test-gui-entry-transcriptomics.R` 16/13 both sides, `message-changed`: the only difference is the actual `<ui>` hash of the
  `transcriptomics_workflow-de-volcano_glimma` step in the seven step messages (4de4ced2... -> 512fa45c...), F288-01 as predicted.
  The other ten files `same`. R CMD check: identical (0 errors, 3 warnings, 3 notes on both sides; `r2/check-compare.txt`).
- Core-hours: 23.32 (R2) + 0.71 (R1) = 24.03 for both tickets together; ceiling 73.3, expected 27.3.

## Stored references that move and wait for the end-of-project re-record (not re-recorded here)
- `tests/testdata/gui-entry/trx_screen.json` lines 1246, 1420, 1591, 1757, 1935, 2129, 2333 (`transcriptomics_workflow-de-volcano_glimma`,
  `<ui> 1c783a3d...`). The entry file already fails these steps on the runner on both sides (13 standing failures), so no new
  failure appears; the new actual hash is 512fa45c4612... on the head.
- Waiting for the harness revision (F288-07b, F288-08): the notebook line 684, `tools/profiling/trx_notebook_reference.R:372-373` and its
  `TRX_NOTEBOOK_SHA256` pin, `docs/qa/workflow-execution/kit/kit-040/product-map.tsv:56`. Listed on parked row 12
  (`parked-20261113.md`) and for the ledger row at the merge. F106-07 and P-27 are closed for the product.

## Not established / seen and not touched
- Glimma's table in a browser (the widget's `cols` and table columns are asserted, not rendered).
- Seen, not touched: `cli` is used in `R/` throughout but is not listed in DESCRIPTION Imports (grep of DESCRIPTION).
