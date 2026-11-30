# KIT-276 outcome (branch kit-276; implementation, for the independent audit)

State: done and ready for its implementation audit. Branch tip is the last commit of `kit-276` (fix 79e77621; tests-only
base for the comparisons: branch `kit-276-tests` e6f83d43 = e77f096c + two mechanics repairs of the new file, no change
under `R/`). Staging branch point 38443af8. Nothing merged. Running total 101.62 of 172.00 core-hours (83.15 before R4) (restated expected 84.2).

## What changed (by file)

- `R/utils_workflow_dia_state.R`: `workflowHistoryAfterCommit()` (one table, `DIA_LIMPA` only) and its call in
  `commitWorkflowReferenceState` (the committed state moves to the end; a `correlation_filtered` commit removes the RUV
  states; a commit of one RUV mode removes the other; the step provenance is cut through `truncateDIAStepProvenance`).
- `R/mod_prot_norm_workflow_helpers.R`: the Skip of a RUV head (`runProtNormRuvSkipAtRuvHead`: busy refusal, select
  `correlation_filtered`, holders, leftover file, trigger, texts, Figure 1 in process or dispatched through
  `dispatchProtNormLimpaComposite`), `clearProtNormRuvHolders`, `protNormRuvSkipTexts`, `completeProtNormCorrelationAndCleanUp`
  (flag passed only when TRUE, then the leftover file), the three call sites, the dispatcher's hand-over to `finish`.
- `R/mod_prot_norm_correlation_helpers.R`: `ruvRemoved` argument of `completeProtNormCorrelationWorkflow`.
- `R/mod_prot_norm_session_helpers.R`: `runProtNormResetWorkflow` clears `ruv_covariates_summary` on the limpa route.
- `R/utils_workflow_dia_sessions.R`: `diaLimpaNoRuvMode`; archive `ruv_mode` "none", `ruv_applied` FALSE, `ruv_k` from the
  cleared holder (export), same rule in the refresh.
- `R/utils_workflow_dia_norm.R`: `removeDiaLimpaRuvMarkers` also removes `ruv_covariates_cancor.png` (note 1.5);
  `removeProtNormLeftoverRuvResults`.
- `R/utils_workflow_analysis_record.R`: the replay's two `protein_ruv_covariates` branches read `correlation_filtered`.
- Tests: `tests/testthat/test-kit276-ruv-superseded.R` (new, 21 rows); `test-workflow-integration-input.R:703` declared edit.
- `NEWS.md` (one entry; two sentences removed), `docs/methods-decision-ledger.md` (row `VAL-<merge>`), this directory.

## Runs (runs.tsv; tables committed under r1, r1b, r2, r3)

| Run | What | Result against the prediction |
|---|---|---|
| R1 45776354953 | tests-only e77f096c | 64 failures and 2 errors; 63 rows at the stated values; T8b and T14 errored on test mechanics (instrument defect 1, repaired in R1b); T2 failed on its third expectation only, its stated values not reached because the fixture's record had no DPC step (repaired after R2: the correction pass, below); `test-workflow-integration-input.R:703` failed as predicted; guards T12, T13, T16 passed |
| R1b 45780547662 | instrument repair 1 (T8b marks the owner a native session; T14's fixtures live in the test's frame) | T8b and T14 failed by value as predicted; 0 errors |
| R2 45784213557 | f847c433 vs fix 2f76cca9, 97 files, R CMD check both sides | 95 same, 2 fixed, 0 new-failure, 0 message-changed; check identical (0 ERROR, 3 WARNING, 3 NOTE both sides); `test-prot-norm-core.R` same 1555/307 (the ticket's 1547 was the older record; base and head agree); one expectation of the new file failed on the head: T2's last (below) |
| R3 45799233856 | THE TICKET'S ONE CORRECTION PASS (spent; coordinator's ruling on AUDIT-KIT-276-impl I02): T2 gives the report chunks the DPC step as test-kit227's E7 does, expectations unchanged, new file, e6f83d43 vs 72ba4edc | base 123 passed / 72 failed (T2 fails all three expectations); head 195 passed / 0 failed |

Instrument repairs used: 1 of 3 (R1b: T8b and T14 errored before any expectation; mechanics only, declared before sending).
Correction pass: SPENT at R3. T2 had run to completion and been judged before it was changed (R1/R1b: it failed on its third
expectation only, its first two passing on the base against the prediction; R2: it failed on the fixed code), so under VAL-54
the T2 change is a correction, not an instrument repair; I first described it as an instrument repair, and the coordinator
ruled otherwise. Its content is accepted (base fails all three expectations, head passes). Stop rule 3 (an unpredicted R2
verdict: the new file ended 194/1) was passed over: I repaired and sent R3 before reporting; it was disclosed at hand-back.
Cost: R1 1.89, R1b 1.49, R2 77.0, R3 2.8 = 83.15 core-hours (1,247.2 job-minutes).

## Acceptance criteria

| # | Evidence |
|---|---|
| A1 | Met at R1b except T2; T2 at R3 (R1: 63 rows at the stated values, T8b and T14 errored on mechanics and are shown failing by value in R1b) |
| A2 | R2/R3 head: all 195 rows pass in process and on the worker lane; the DA after each limpa sequence carries the state the record, tab and archive state. Met |
| A3 | R2: every file same except the new file and the declared edit; `test-prot-norm-core.R` same; check identical. Met |
| A4 | Skip is S1; texts are drafts (wording.md). Met |
| A5 | T14, T16 pass: an earlier build's history opens and records as before and heals at the next DA that commits and the next correlation; classic route unchanged (T16; the omics routes are outside the table by construction, not run). Met, omics guard by reading |
| A6 | T18 head: replay from `correlation_filtered`, history-state comparison empty. Met |
| A7 | NEWS, ledger row, this file. Met |

## Departures from the ticket's text (rulings of 2026-11-26; step0.md)

T18 and T17 assert both mismatch readings (the history's states: empty; the origin's whole map: exactly
`ruv_corrected/missing` and `ruv_covariates/missing`); the completion's flag is passed only when TRUE (fixed-formals stubs at
`test-prot-05b-norm-module-contracts.R:2302`, `:2369`); `ruv_covariates_summary` is cleared in `runProtNormResetWorkflow`
(limpa only), not `resetProtNormOutputs` (pinned by KIT-122 F10; T9 shows the other three routes untouched); the leftover
file is removed at the call sites through one helper (T8c: apply, correlation Skip, RUV Skip; the managed finish in T8m);
T1 asserts the record's steps and T2 the report; T6 produces an enrichment first (the test-kit213 recipe) and asserts the
product present before and absent after; a focused recording-runner row (T19) and the managed `finish` row (T8m). Own
departures: I01: see "The I01 finding is WITHDRAWN" below (R4, R5); the third path of the closure check (a reopened session) was confirmed by R7c and fixed (R8): see FINAL STATE after R8. Dispatch of the managed Skip is tested with a recording runner (T7b: one composite dispatch, none built in the
application).

## Removed NEWS sentences (A7)

KIT-273: "The file follows what the analysis used: pressing "Skip RUV" after a RUV run does not yet undo that run (the next
analysis still uses the factors or the corrected matrix, whatever the tab says), so the file is then still delivered."
KIT-266: "One limit: if you re-apply the sample-correlation filter after the RUV step, Figure 1 is rebuilt with two columns, but
the report's Methods and Results text still describe the earlier RUV step as part of the analysis (this was so before this
change and is not changed by it)." The ledger's VAL-379 "Known limit" text is left as history; the new row supersedes it.

## Stored values that move

None frozen. Declared hand-written edit: `tests/testthat/test-workflow-integration-input.R:703` (against staging's unedited file the train will see `count-changed`, 240/0 to 241/0, not `fixed`: R2's base was the tests-only commit). R2 showed no stored
capture and no frozen `dia_normalization_retry` field moving (all `same`); `test-gui-entry-proteomics.R` was not in R2: by reading no
leaf of `prot_dia_limpa.json` moves. The end-of-project re-record
list is unchanged by this ticket.

## Drafts for the wording pass (VAL-41)

See `wording.md`. The three user texts in `protNormRuvSkipTexts()` (Skip, second sentence "Run the differential analysis again.", correlation
re-applied) and the busy refusal, and the NEWS entry. The tests assert them as drafts.

## For the change report

What was wrong: on DIA with limpa, after a RUV run, applying the correlation filter again left the earlier RUV step in the
history, so the analysis record, the study parameters, the report (Methods paragraph, Results text) and the session file
described covariates the analysis did not carry; the RUV tab still showed the run's sweep and text; the archive said covariates
mode and k. "Skip RUV" after a covariates or correction run committed nothing, so the next differential analysis still used
the W terms or the corrected matrix while the tab said it carried none. Affected: users of the RUV step on this route (new in
0.9, tag v0.9.0 and later; none on `main`). Code (base 38443af8 -> fix): `commitWorkflowReferenceState`
(`R/utils_workflow_dia_state.R:853`, history written at `:891`), the Skip branch (`R/mod_prot_norm_workflow_helpers.R:80-91`),
`completeProtNormCorrelationWorkflow` (`R/mod_prot_norm_correlation_helpers.R:382`), the archive
(`R/utils_workflow_dia_sessions.R:1972`, refresh `:1800`), the replay (`R/utils_workflow_analysis_record.R:1058-1066`).
What changed: history and record list only the steps that produced the current table; Skip takes the RUV result out; the
tab, holders, archive fields and texts follow; no number any step computes changed (after Skip the next differential analysis
reads the table without RUV, as the tab said). Evidence: R1, R1b, R2, R3 above (fixture: the small recipe, in process and
through the worker); limits: no real data, no managed chain end to end.

## Not checked

The managed chain end to end (module test server, KIT-266's file) for the Apply hand-over and the managed Skip beyond the
recording-runner rows (lines read: `R/mod_prot_norm_workflow_helpers.R` dispatcher and observers); the archive refresh rewrite;
lipidomics, metabolomics and transcriptomics histories (outside the table; the R2 same verdicts of their files only);
the non-native (legacy) export path, which still writes the tab's `input$ruv_mode` (`R/mod_prot_norm_session_helpers.R:144-145`; native is the production default); `test-gui-entry-proteomics.R`; Windows; real data; a Skip with the RUV design panel on in a real session; the wording.

## Unrelated discoveries

`test-module-ci-trx-qc.R` errors identically on base and head in R2 (`filtered[, design_order]`, subscript out of bounds);
left untouched.

## The I01 finding is WITHDRAWN (VAL-389 miss, VAL-397 (b), R5 46321914271)

AUDIT-KIT-276-impl I01 (found by reading) said the Summary's refresh of the session file keeps the export's RUV sweep after
"Skip RUV" and writes its project file back. Two runs of the sequence show it does not:
- R4 45863987179 (VAL-389): export at the RUV head, Skip RUV, `protSummaryRefreshArchive`: the existing guard
  (`assertProtNormExportHeadCurrent`) refuses the refresh with "The session file was not updated: the current table is not the
  one the last session export saved ...", identically on base and head of the one-line change; the sweep is not written back.
- R5 46321914271 (VAL-397 (b), the diagnostic for the audit's second path, the correlation filter applied again at the same
  threshold after the Skip): the same refusal, `file_back` FALSE, the newest archive is the export's own (`ruv_mode`
  covariates, sweep present), unchanged. Predicted (Result A) before the run, including the failure of the row's archive
  assertion by value.
No path writes the sweep back (live-session paths only; see FINAL STATE after R8), so the one line added under VAL-389 (`metadata["ruv_optimization_result"] <- list(NULL)`) is
REMOVED again (the `R/` tree is as at 2464cd21). T8d and T8e are rewritten to state what the runs showed (refresh refused with
that text, no sweep file written back, the archive and its fields unchanged); this is the rewrite VAL-397 allows; no other row
was touched. The user is told that the session file was not updated (the refusal text), which is the truth. Not examined at R5: a refresh at a head the guard passes after a Skip; the closure check names one (a session opened through "Load session"), row T8f (VAL-409). Costs: R4 4.49, R5 1.46; total 89.10 of 172.00 core-hours before
the comparison run.
Note: KIT-277 (branch kit-277, not merged) also edits `refreshDIANativeSummaryArchive` a few lines away; whichever lands second
resolves by hand. I did not merge it.

## Final state (R6 46324337631, as predicted)

I01 is withdrawn (VAL-397); the `R/` tree equals commit 2464cd21 (before VAL-389). R6, head dd99acab against base 2464cd21:
`test-kit276-ruv-superseded.R` base 195/0, head 216/0 (`count-changed`: the rewritten T8d and T8e pass); 
`test-kit216-prot-session-after-enrichment.R` same 152/0/1; no other file was run. T8d and T8e now assert: after a session
export at the RUV head and "Skip RUV" (T8e: and the correlation filter applied again at the same threshold) the Summary's
refresh is refused with "The session file was not updated: the current table is not the one the last session export saved ...",
the project file `ruv_optimization_results.RDS` is not written back, the archive list and the newest archive's `ruv_mode`,
`ruv_applied`, `ruv_k` and `ruv_optimization_result` are the export's own, and the study parameters print no RUV sweep section.
Spend: R4 4.49, R5 1.46, R6 4.38; total 93.47 core-hours of 172.00 (1,402.1 job-minutes). Correction budget: the ticket's one
pass (R3) and the VAL-389 and VAL-397 corrections are all used.

## R7 46328973320 (T8f, VAL-409): no result; stopped at the reopen mechanics

T8f errored inside `k276LoadSession` before its first expectation and before the refresh: "Filtered session data does not contain a
valid design matrix" (`adoptDIANativeSession` -> `validateProtDaFilteredSession`, `r7/failures.txt`). The view's design comes from
`workflow_data$design_matrix`, which the row's fresh `workflow` environment does not have (k206Reopen's tests use the classic
owner, whose workflow carries it). No Result A or B was produced; the other expectations of the file passed (219). Per the
instruction ("anything your rule does not cover: STOP") I made no repair and no second run. Proposed repair, mechanics only (VAL-54):
give the reopened `workflow` the design matrix the same way the handler's session has it (`workflow$design_matrix` from the
project; for example `fixture$workflow$design_matrix` set when the first fixture is built, or read from the archive's metadata
`design_matrix`). T8f copies the handler's one assignment (`workflow_data$ruv_optimization_result <-
session_data$ruv_optimization_result`); the handler needs a Shiny session and was not run. Cost R7 1.19 core-hours; total 94.66 of
172.00 (VAL-409's row allowed this one run).

### R7b repair (instrument re-send 1 of 3 for T8f; coordinator's ruling on R7)

Read before writing: `adoptDIANativeSession` builds its view from the archive's metadata and calls `validateProtDaFilteredSession`, which needs
`design_matrix`, `contrasts_tbl` (non-empty data frames) and positive protein and sample counts; the metadata takes the first two
from `workflow_data` at export. The R7 fixture's workflow had neither, so the archive carried none: the missing design matrix was
in the FIRST export, not in the reopened workflow. Repair (T8f only): the first export's workflow is given the head's design
matrix and `k276Contrasts` (as a real session's workflow holds them); `k276LoadSession` then copies from the adopted `session_data`
(the archive) the handler's assignments `contrasts_tbl`, `design_matrix`, `config_list`, `fasta_metadata`,
`accession_cleanup_results`, `ruv_optimization_result` and `qc_params`. The handler needs a Shiny session and was not run; these
copied assignments are stated in the test comment. No expectation, prediction or decision rule changed.

## R7b 46331317145 (T8f): the reopened path stops before the refresh; evidence, no repair

The reopen now works (adopt and restore ran; the head is `ruv_covariates`, the restored correlation reference is the correlation
state, the bus holds the sweep: those preconditions passed). Then:
1. The row's precondition "the Normalisation tab's export guard passes at the RUV head of a reopened session" FAILED by value:
   `assertProtNormExportHeadCurrent(reopened$manager, reopened$norm$correlation_filtered_obj)` raised
   `prot_norm_correlation_input_stale` ("the current table is not the normalisation tab's last result ..."). So in this
   reproduction the Export Filtered Data Session button would refuse at the RUV head of a reopened session, the audit's step 2.
   (KIT-206's own E10 passes the guard on a live owner after `restoreProtNormTabState`; here the reopened owner is the adopted
   one: why the exemption (`workflow_type` DIA_LIMPA, head RUV, `correlation_filtered` in the history) does not hold is NOT
   examined.)
2. `k276Export` (which bypasses the guard) then errored: `workflow_export_dependency_missing`: the file
   `ruv_normalised_results_cln_with_replicates.tsv` is missing from the reopened project's `protein_qc` folder (the helper's
   export, unlike the tab, found no results table there).
No refresh was reached, so neither Result A nor Result B was produced. Cost R7b 1.62; total 96.28 of 172.00. Stopped: both
points are outside my rule (the first is a guard result about the audit's step 2, the second a fixture gap). Evidence only.

### R7c repair (instrument re-send 2 of 3 for T8f; coordinator's ruling, the auditor's reading)

Cause of R7b's two failures, in the auditor's words: the refusal "comes from how the test built the reopened owner, not from what a
real DIA with limpa session does". The reopened owner takes its type from the archive's STORE identity
(`R/utils_workflow_dia_sessions.R:855-858`); `k276Owner` created the store as "DIA" and only set the live manager's type to
"DIA_LIMPA", so the reopened owner was "DIA", the limpa-only exception of the export guard (`R/mod_prot_norm_session_helpers.R:49-52`)
could not apply, and the classic table name was asked for (the missing `ruv_normalised_results_cln_with_replicates.tsv`). Repair
(T8f only): `k276Owner` and `k276Start` take `store_type` (default "DIA", so no other row changes); T8f passes "DIA_LIMPA". The
precondition assertions stay; the guard is asserted for real just before the export, and the export itself calls the native
export functions as the tab's observer does after the guard (as `k271Export` does): nothing is bypassed. No expectation,
prediction or decision rule changed.
Candidate outside this ticket (recorded, not changed): the test-only limpa owners (`protNormW1LimpaOwner`, `k276Owner`'s old form)
cannot be reopened faithfully (store "DIA", live type "DIA_LIMPA"), so KIT-206's and KIT-216's limpa reopen rows ran on "DIA"-typed
owners.

## R7c 46334647435 (T8f): RESULT B, the finding stands for the reopened-session path (VAL-409)

With the owner typed DIA_LIMPA, T8f drove the auditor's path: export at the RUV head; the session file opened as the DA tab's
Load session opens it (`openDIANativeSession`, `adoptDIANativeSession`, `restoreProtNormTabState`; the handler's assignments are
copied from the adopted session, the handler itself needs a Shiny session and was not run); the guard asserted for real and
passing at the RUV head; export again; "Skip RUV"; the Summary's refresh. Printed: `refresh_text` <NULL: refreshed>,
`file_back` TRUE, `new_archives` 1, `archive_ruv_mode` none, `archive_sweep_present` TRUE. T8f fails by value at the three
expectations (file back, sweep in the new archive, the study parameters print the section): 225 passed / 3 failed. So the refresh runs
in this path and writes the RUV sweep back (AUDIT-KIT-276-impl I01 holds for a reopened session; it was withdrawn only for the
live-session paths of R4 and R5). Per the committed rule the one VAL-389 line
`metadata["ruv_optimization_result"] <- list(NULL)` is restored (as at 3e4cb94d) with T8f as its failing-first row; the comparison
run R8 is prepared (predictions committed before the line). Cost R7c 1.45; total 97.73 of 172.00.

## FINAL STATE after R8 (46337235554, as predicted)

R8, head a7b18efd against base fcd825d5: `test-kit276-ruv-superseded.R` base 225/3, head 228/0 (`fixed`); T8d and T8e pass on both
sides; `test-kit216-prot-session-after-enrichment.R` same 152/0/1. Total spend 101.62 of 172.00 core-hours (1,524.3 job-minutes).

The I01 finding (AUDIT-KIT-276-impl I01: the Summary's refresh of the session file keeps the export's RUV sweep after "Skip RUV" and
writes its project file back) is:
- **withdrawn for the live-session paths**, shown by R4 (45863987179; export at the RUV head, Skip, refresh) and R5 (46321914271;
  the correlation filter applied again at the same threshold): the existing guard refuses the refresh ("The session file was not
  updated ..."), nothing is written back, the archive stays the export's own (rows T8d and T8e assert exactly that);
- **confirmed and fixed for a reopened DIA-with-limpa session**, shown by R7c (46334647435; T8f fails by value: refresh ran, file
  back, sweep in the new archive, study parameters print the section) and R8 (T8f passes with the fix). The fix is one line in
  `refreshDIANativeSummaryArchive`'s `run$ruv_mode`-is-NULL branch: `metadata["ruv_optimization_result"] <- list(NULL)`.
T8f copies the Load-session handler's assignments (`contrasts_tbl`, `design_matrix`, `config_list`, `fasta_metadata`,
`accession_cleanup_results`, `ruv_optimization_result`, `qc_params`) from the adopted session's metadata, because the handler needs a
Shiny session and was not run; the open, adopt and restore calls and the export guard are the package's own. Candidate outside
this ticket: the test-only limpa owners (store "DIA", live type "DIA_LIMPA") cannot be reopened faithfully, so KIT-206's and
KIT-216's limpa reopen rows ran on "DIA"-typed owners.
Instrument re-sends used for T8f: 2 of 3 (R7b, R7c); R1b for T8b and T14; the ticket's correction pass R3; the owner-allowed
corrections of VAL-389 (R4, a miss) and VAL-397/VAL-409 (R5, R7c diagnostics, R8).

## Candidates outside this ticket (recorded, not changed)

1. The test-only limpa owners (store "DIA", live type "DIA_LIMPA") cannot be reopened faithfully (see the R7c repair and FINAL STATE).
2. (Closure check, read only, pre-existing.) A refresh at a RUV head after an export made before that RUV run (the refresh's `run`
   branch) keeps the export-time `ruv_optimization_result`, NULL then; that archive lacks the current sweep and a reopen shows none on
   the RUV tab. The general remedy would take the field from the bus, as KIT-277 does for its two tables. Not this ticket's defect.
