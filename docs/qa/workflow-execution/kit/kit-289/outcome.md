# KIT-289 outcome: proteomics in-process failure notices show the hint lines

Status: implemented on branch `kit-288-289` (commit "KIT-289: ..."), verified by one combined run with KIT-288.
Plan audit applied: `tickets/kit/audits/AUDIT-KIT-288-289-plan-20261130.md` (F289-01 to F289-04), ticket r1.1; coordinator
rulings: `cli::ansi_strip(conditionMessage(error))` (F289-03), `test-kit266-limpa-combined-qc-figure.R` dropped from scope (F289-04).

## What changed
- `R/mod_prot_norm_workflow_helpers.R:611` (`handleProtNormNormalizationError`) and `:268` (`reportProtNormRuvCovariatesError`),
  `R/mod_prot_norm_correlation_helpers.R:444` (`handleProtNormCorrelationError`): the notice text uses
  `cli::ansi_strip(conditionMessage(error))` instead of `error$message`. The package idiom exists elsewhere, e.g.
  `R/mod_prot_design_import_helpers.R:956`, `R/utils_workflow_omics_design.R:506`.
- Reach (F289-02): proteomics. Notices 1 (normalisation) and 2 (correlation Apply and Skip) reach DIA, DIA with limpa, TMT and
  label-free; notice 3 (RUV-III covariates) is DIA with limpa only.
- For an error raised with a parent the notice now also carries the "Caused by error" lines, as the worker path already does
  (parity, F289-03a; test N6). Colour codes are stripped (N7).
- The text at `mod_prot_norm_workflow_helpers.R:268` also feeds the covariates summary box and a log line: both show the same full text.
  The log lines of notices 1 and 2 keep the first line only (unchanged).
- New `tests/testthat/test-kit289-failure-notice-hints.R`: N1 to N4, N6, N7 fail on the base by value, N5 (guards, 7 expectations)
  passes on both. The ticket's N6 (end to end on the heavy fixture) was dropped as the ticket allowed; the file's N6 and N7 are the
  audit's parity and colour rows. NEWS.md: one line under Fixes (draft, the owner's wording).

## Evidence (one combined run with KIT-288; predictions: `../kit-288/predictions.tsv`)
- R1 (run 46378573963): new file alone on the tests-only commit: 10 passed / 16 failed as predicted, all failures by value.
- R2 (run 46380239993, `r2-compare.tsv` here, full record in `../kit-288/r2/`): new file 10/16 -> 26/0 (`fixed`); the 17 other files
  `same` (`test-prot-norm-core.R` 1543/319 both sides). R CMD check identical to the base.
- The in-process captures that the parked row expected to move "at the next re-freeze" hold no notice text with hint lines: none moved.
- Core-hours: see KIT-288's outcome (one request, shared): 24.03 against 73.3.

## Stored references: none move. Left as is (record only)
- `test-prot-norm-core.R:1517-1521` helper comment says the hints differ between the managed and in-process paths; after this ticket
  they no longer do (the first-line comparison still passes). Not edited.

## Merge record (coordinator)

Merged to `v0.9-staging` on 2026-11-30 with KIT-288 (one branch, `kit-288-289` 5d436281), after the implementation audit (both tickets: MERGE). Label note: the comparison tool reports `tests/testthat/test-kit289-failure-notice-hints.R` as `fixed` (it went from failing to passing) where the predictions file said `count-changed`, and `test-trx-publication.R` as `message-changed`; the tool gives each file the first verdict that applies in the order new-failure, message-changed, fixed, count-changed, same, so `count-changed` only appears when no test changes state or message. The counts and per-test rows were exactly the predicted ones; the labels in the predictions file were wrong, not the results. Not checked for this run: that the six shard jobs' libraries agree (the committed `library.tsv` is one job's). The comparison ran on the tree before the fastduckdb re-pin (VAL-442); the changes are a display list and notice text and do not touch that dependency.
