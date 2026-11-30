# KIT-279 outcome (2026-11-30): implemented, R1 as predicted, R2 stopped on two unpredicted results

Branch `kit-279` (see the hand-back for the head). Package commit of R2: `94e71e2e947ffd91bedf9b9c8eca027c57189ed6`; base
staging `2ec492a15bddbc364f0d0432f0fbbaf5c690c772`. Step 0: `step0.md`. Runs and cost: `runs.tsv`.

## What changed

- `R/utils_workflow_dia_state.R`: `workflowHistoryAfterCommit` gains the DIA, LFQ and TMT rows (a commit of `normalized` removes
  `ruv_corrected` and `correlation_filtered`; of `ruv_corrected`, `normalized` and `correlation_filtered`; a `correlation_filtered`
  commit only moves to the end); `runDIAReferenceQvalue` calls the guard.
- `R/utils_workflow_dia_products.R`: `assertQcStepNotApplied` (class `prot_qc_step_applied`, text 1), `DIA_QC_PEPTIDE_STEP_TITLES`,
  `protQcManagedApplyAllowed(workflowData, label, state_name, managed_step, head)`, text 2 in `assertProtQcHeadNotNormalised` and
  `abortDIANormalisedInput`.
- Guard calls: eight protein in-process sites (cleanup, dedup, intensity, replicate, IQ rollup tab files; DPC quantification,
  between-sample normalisation and peptide count filter in `R/utils_workflow_prot_declarations.R`), six peptide runners
  (`R/utils_workflow_dia_qc_rollup.R`: groups, precursor rollup, sample filter; `R/utils_workflow_prot_declarations.R`: Log2 Matrix,
  accession cleanup; `R/utils_workflow_dia_state.R`: Q-value), all after the step's own resume check; seventeen managed sites
  (eight protein, nine peptide), only when no publication is waiting.
- `R/utils_workflow_analysis_record.R`: the replay reads every `normalization-ruv` step from one source (`normalization_source`).
- Tests: new `tests/testthat/test-kit279-history-superseded.R`; declared edits in `test-prot-norm-input-current.R`,
  `test-kit206-prot-norm-export-guard.R`, `test-workflow-integration-input.R`; two edits the ticket did not list
  (`test-kit276-ruv-superseded.R` T16, `test-kit216-prot-session-after-enrichment.R` G20), see the hand-back.
- `NEWS.md` (one entry), `docs/methods-decision-ledger.md` (one row, id `VAL-<merge-279>`).

## Runs

- **R1** (run 46361134385, package 977431b46, new file only): 15 of 16 tests failed by value, N14 passed: as predicted
  (`r1-verdicts.tsv`). 1.58 core-hours.
- **R2** (run 46364001149; 124 files; 4 shards a side; check both): 121 files `same`; `test-prot-norm-core.R` base 1543/319 to
  head 1483/379, exactly the predicted counts (the tool's label is message-changed); R CMD check identical (0 ERROR, 3 WARNING,
  3 NOTE on both sides, 6 findings, none only on head). **Two results were not predicted** (`r2-verdicts.tsv`):
  1. `test-kit279-history-superseded.R`: 196 passed, 1 failed. N9's second part (the older in-order two-run record) raised
     `workflow_replay_unsupported` before any replayed table was compared. By reading: planting `normalized` back into the history
     leaves it with no step-provenance entry (the `ruv_corrected` commit cut it, `truncateDIAStepProvenance`), so the record lists it
     as a `legacy` step and the replay refuses `legacy` steps (`R/utils_workflow_analysis_record.R:1005`). A defect of the test's
     construction, not shown to be a defect of the code; the replay change itself is untested by this row on the head.
  2. `test-kit276-ruv-superseded.R`: 228 to 229 passed (my edit of T16 replaces two expectations by three).
- Cost: R1 1.58 + R2 83.75 = 85.33 core-hours of the ceiling 172.00. Rule VAL-54 and AGENTS.md: stopped, not re-sent.

## Stored values that move (wait for the end-of-project re-record)

Six KIT-111 captures of `test-prot-norm-core.R` (`dia_normalization_manual`, `dia_correlation_apply`, `dia_correlation_reapply`,
`dia_correlation_skip`, `dia_normalization_refused`, `dia_normalization_retry`): 60 new failures, base 1543/319 to 1483/379 on the
runner. No frozen digest or test data file was edited.

## Not checked

No R was run on the laptop; every behaviour above is the runners'. The older two-run replay (N9, second part), the managed
path of the guard for the nine peptide tabs (no test presses them; the code is the same call), LFQ and TMT for the Quality
Control guard (the guard is route-free; tested on DIA), Windows, real data.

## For the change report

What was wrong: after pressing "Run Normalization & RUV" again (another mode, or after the correlation filter) the record, the study
parameters and the report named runs and a correlation filter the analysis did not use; a Quality Control step pressed again was
applied to its own result while the record showed one application and a replay differed silently. Who: label-free, TMT and DIA
users (new in 0.9; the Quality Control case also on `main`, which has no record). Where: `workflowHistoryAfterCommit` (the history
rule), `assertQcStepNotApplied` and its call sites, the replay's `normalization_source`. Evidence: R1 and R2 above.
