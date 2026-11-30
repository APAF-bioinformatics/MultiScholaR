# KIT-279 outcome (2026-11-30): implemented; R1, R2 and the correction runs R1b and R2b read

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
Control guard (the guard is route-free; tested on DIA), Windows, real data. Also not asserted by any test (audit K279-I04): the older out-of-order record "stays refused" check; the report
parameters (`workflowRecordReportParameters`: `ruv_applied`, `best_k`) and the record step's `ruv_applied` after N1 to N3; "an older
history replays as before" (N10); LFQ and TMT for the guard (N7); the peptide own-head, outputs-complete case (N8 presses at a later
head on a planted history); the managed press with saved but unpublished outputs and no waiting publication.

## For the change report

What was wrong: after pressing "Run Normalization & RUV" again (another mode, or after the correlation filter) the record, the study
parameters and the report named runs and a correlation filter the analysis did not use; a Quality Control step pressed again was
applied to its own result while the record showed one application and a replay differed silently. Who: label-free, TMT and DIA
users (new in 0.9; the Quality Control case also on `main`, which has no record). Where: `workflowHistoryAfterCommit` (the history
rule), `assertQcStepNotApplied` and its call sites, the replay's `normalization_source`. Evidence: R1 and R2 above.

## Correction (VAL-54, the one correction pass; coordinator's ruling of 2026-11-30)

- N9's second part failed on the head (`workflow_replay_unsupported`): the planted older record listed `normalized` as a `legacy` step
  because its step-provenance entry had been cut with the history. Corrected in the test only: the entry saved after the skip click is
  restored with the plant (`k279Plant(..., provenance = )`), and the two runs use different methods (quantile skip, then cyclicloess
  RUV) so that a replay of the RUV run on the skip run's output differs from the live table. No product code changed.
- **R1b** (run 46390841650, package e45aef133 = staging code plus the corrected test): N9 fails by value on both replay equalities
  and on the history precondition; 15 of 16 tests fail, N14 passes: as predicted (`r1b-tests.tsv`).
- **R2b** (run 46390846182, package 720d60b5, base 2ec492a1): new file 199 passed, 0 failed (N9 replays row 16 (skip, then RUV, a one-run record) and an older in-order record `normalized, ruv_corrected, correlation_filtered` to the live table; rows 11 and 12 are not replayed: they hold by reading only, as one-run records like row 16);
  KIT-276 228 to 229, KIT-216 152/0/0/1 (`r2b-compare.tsv`). The other 121 files and the R CMD check of run 46364001149 stand: the
  package code is the same on both sides, the correction touches only the new test file.
- Cost: R1 1.58 + R2 83.75 + R1b 1.48 + R2b 4.77 = 91.58 core-hours of 172.00.

## Edits of existing tests (before and after)

| File, test | Before | After | Listed in the ticket |
|---|---|---|---|
| test-prot-norm-input-current.R `k182RunText`, `k182QcText` | text with "until the current step is <step>, the last quality-control result" | text 2 of the ticket (no step name) | yes |
| same, T10 (g) | two runs, then Revert | the earlier history (`normalized` before `ruv_corrected`) planted before the Revert | yes |
| test-kit206-prot-norm-export-guard.R E3, E12 | history `normalized, ruv_corrected, correlation_filtered` reached by presses | planted before the assertion (`k206PlantEarlierRun`) | yes |
| test-workflow-integration-input.R | comment only | comment only | yes |
| test-kit276-ruv-superseded.R T16 | tail `normalized, correlation_filtered` and head `normalized` | tail `normalized`, no `correlation_filtered`, head `normalized` (one expectation more) | no; accepted provisionally by the coordinator |
| test-kit216-prot-session-after-enrichment.R G20 | skip, RUV, correlation, then Revert to `normalized` | earlier history planted before the export | no; accepted provisionally by the coordinator |

## Stored values that move (wait for the end-of-project re-record)

`tests/testthat/test-prot-norm-core.R`, runner base 1543/319 to head 1483/379 (60 new failures). Per capture, fields that now fail (they passed
before): `dia_normalization_manual`, `dia_correlation_apply`, `dia_correlation_reapply`, `dia_correlation_skip`,
`dia_normalization_refused`, `dia_normalization_retry`: in W1 (a) and in W2 `history`, `head_history`, `outputs` (6 captures x 3 fields x
2 blocks = 36); in W3 unmanaged and managed `history`, `head_history` (6 x 2 x 2 = 24). `states`, `provenance` and `record` already failed
on the runner and change their messages only.

## Seventh stored value (audit K279-I01)

KIT-105's frozen digest `protNormCoreOutputDigests$normalization_manual` (`tests/testthat/test-prot-norm-core.R:57`, compared at `:200`)
also moves: the block "the normalisation action and the correlation action give the recorded output through the moved functions"
presses skip, then manual, and its digest includes the history, which no longer holds `normalized`. The block already fails on runners
on this digest; counts unchanged (`message-changed`). It waits for the end-of-project re-record like the six captures; not re-recorded.

## Audit repairs (K279-I02, I03; commits a6c94fc31, 60d884304)

I03: N14 row, a step with pending outputs pressed again resumes (no code change). I02: `protQcManagedApplyAllowed` counts a waiting
publication as the retry only when its `owner$manager` is the current owner (`apply` drops one left by a replaced project); the N7
(managed) retry mock now carries the owner, and a row with another owner is refused with text 1. Predictions: `predictions-i02-i03.tsv`.
Before the fix that row would fail (any non-NULL pending turned the guard off: `applied` 1, no error): stated by reading, not run
(one head-only run only). Run results: see runs.tsv.

Run 46401569330 (package 18ce4933, head only): test-kit279-history-superseded.R 207 passed 0 failed; test-kit289-failure-notice-hints.R 26/0; both as predicted. Total 93.46 core-hours of 172.00.
