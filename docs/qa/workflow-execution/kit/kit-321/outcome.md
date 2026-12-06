# KIT-321 outcome

State after the correction pass (VAL-677): code head `013c17726` (R and NEWS identical in `5d9ff4760`); the later commits are test code and records. Ticket r0.2 sha256 69181e54965e2829755c9efe70d6609110b7b28d04562c83c7c34fa5900e5d52 (r0.2 as first written: 0daea57f...; the F-2 note was added after).

## What shipped
In a session without a runner an automatic request computes the cheap part and records the stage whose shuffle part is skipped (`normData$ruv_diagnostics_pending`); the panel shows `diag_compute_pending` and the one Compute control; Compute computes the shuffle part of that stage with `requested = TRUE` after a notice handed to the browser first (`onFlushed`), and clears the pending stage only when a shuffle part is delivered without a message. A press queued during the compute computes nothing. A new head recomputes pending from the products it holds (VAL-677 I-02; the first version cleared it). Compute is offered after `timed_out` in both session types (and not twice when pending is set). Managed path unchanged. Strings only in `omicGuiRuvTexts`, numbers through the formatter. NEWS line added.

## Stated limits and divergences
- The unmanaged Compute has no time limit and cannot be stopped (managed worker 1,800 s); 782 s measured at 20,000 x 100.
- Divergence from conventions/R-shiny.md (ExtendedTask) recorded in the module header, under the existing-code scope rule.
- Records: an unmanaged session's record holds no D3, D4 or D8 until Compute is pressed, and then a `requested = TRUE` shuffle product.
- KIT-317 F-2: `ruvDiagWithDeadline` is reached only from the shuffle part of `computeRuvDiagnostics`, never in an unmanaged session until the analyst's Compute, which passes NULL seconds (no limit set or cleared); asserted in A2. Residual: the managed worker's automatic shuffle still uses it (wrapper unchanged).

## Evidence
See runs.tsv, spend.tsv. Dependents: 12 same, 4 message-changed as predicted, no new failure. R CMD check identical to base.

## Stored references moved (VAL-410 re-record; already failing on both sides, message-changed only; never edited)
- test-omic-norm-module.R: (b) lipid and metab RUV skip and ITSD off; (b) lipid and metab RUV manual; (b, c) lipid and metab RUV automatic.
- test-trx-norm-module.R: (b-trx) in process automatic run then reset; manual run (k 2, 10 %).
- test-omic-da-module.R: (b) in process trx_refusals, trx_main.
- test-omic-summary-module.R: (b) trx_main, trx_technical.

## Correction pass (VAL-677; implementation audit I-01 to I-08)
- **I-01:** the deferred Compute runs inside `shiny::isolate`, so the tab's log (which reads `normalization_log`) works in the flushed callback of a real session. Test: the stored `onFlushed` callback is run at top level through a session proxy over a mock session, with the real `omicNormAddLog` and a failing compute (a message and an error): no error escapes, the log line is written, the pending stage and the notice removal hold. It fails on the prior code ("Can't access reactive value 'normalization_log' outside of reactive consumer", run R5 base) and passes on head. Three re-sends under VAL-54 (iv) (R3 to R5; ticket 5.6's one-pass limit governs result corrections, not instrument re-sends, VAL-678 (3)) were needed for the test's own mechanics (R1 to R4 gave no result for it): subclassing the mock session failed twice, then a non-exported function; none touched code.
- **I-02:** pending is now derived from the head's products when a head is read (`ruvDiagnosticsPendingStage`: unmanaged, cheap part held, shuffle part absent, latest stage first), and still set by an automatic request that skips a shuffle part. A9 amended; new test for return to the tab after a run and a restored head; both fail on the prior code (R1, R5) and pass on head.
- **I-07:** the pending control is now suppressed in every row and drawn once, in row 1 (local to `ruvDiagnosticsAssayTags`). Residual, recorded: with no pending stage, two assays that both have a D3 `not_computed_size` or `timed_out` still draw two controls with one id (widened for `timed_out`, including in managed sessions); both buttons are bound (Shiny logs a console warning about the duplicate id) and either asks for all assays of the stage. Not repaired (a section-level control is a larger change).
- **I-03:** A2's base side was an instrument failure; the behavioural fail-first comes from A1, A9 and T13, and A2, A3 and A8 error on base at the absent `ruvDiagnosticsNotice` binding. The head field `ruv_diagnostics` did not move in `test-omic-norm-module.R` (only the rendered outputs moved, 26 labels), fewer moves than predicted. A8 is a mock-session test (not the plan's recording stand-in, which cannot host `isolate()`); it falsifies a synchronous compute (`events == "notice"` before the flush); the I-01 test is the recording-callback test. The tests changed after run A never ran on base; by reading their base outcome is unchanged (A2, A3, A8 error at the binding, A4 fails on the count).
- **I-04:** `test-module-ci-trx-app.R` ran in R2: `same`.
- **I-05, I-06:** NEWS and OWNER-WORDING-0.9.2.md revised (the ticket draft read "the slower RUV diagnostics" and named neither a run, D8 nor the screen's headings); `@return` added to `ruvDiagnosticsNotice` and `ruvDiagnosticsComputeStage`, the route doc and the comment's source corrected.
- **I-08:** run B was priced at 9.3 core-h and cost 23.86 (8 shards per side each installing the library); the correction pass was priced from actuals: R1 1.86, R2 10.62.
- Dependents in R2 (base eb246fdb9 against `013c17726`): `test-omic-norm-module.R`, `test-trx-norm-module.R`, `test-omic-da-module.R`, `test-omic-summary-module.R` message-changed on the same labels as before (already failing on both sides, VAL-410); `test-module-ci-trx-app.R` same; R CMD check identical both sides. Total spend 46.77 of 48 core-h.

## N-01 correction pass (VAL-678)
Defect of the first correction (audit N-01): `ruvDiagnosticsPendingStage` fell through to the before stage when the after stage already held both parts, so a head after a run could offer Compute for a stage-before shuffle computed on post-run state. Repair: pending is derived only for the stage the tab requests for this head (frame: `before` only when `ruvDiagnosticsBeforeApplies`, else `after`; proteomics: the observer's stage), by `ruvDiagnosticsPendingStage(held, runner, stage)`. Test N-01: returning to the tab with the after stage complete, and a restored project with it complete, give no pending stage and no request, plus the helper's three arguments. Records N-02 and N-03 corrected above. The I-07 leftover (duplicate ids with nothing pending) goes to the post-0.9.2 backlog (VAL-678 (4)).
