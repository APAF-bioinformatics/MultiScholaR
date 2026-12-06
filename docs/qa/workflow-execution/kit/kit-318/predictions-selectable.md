# KIT-318 r0.4 predictions: selectable raw counts (VAL-643 (1)), written before the request

Change: `ruv_estimation_counts` (`upper_quartile` default, `raw`), declared by the variant of the legacy `trx_ruv_grid` declaration that a request naming it selects; the tab's radio; the outcome `ruv_estimation_counts` on steps that carry the marker. Ceiling for this pass and the merged-head run: 15 core-h. The merged-head run (I04) follows this pass.

Run 1 (new tests, base = dbaa534c plus the new test file, head = the commit under test; dependents on the same pair, no R CMD check):
- `test-kit318-trx-legacy-estimation.R`: on base the three new tests fail by value ((T9) raw selectable, (T9, managed), (T8, VAL-643)); every older test and the added T4 expectation pass on both sides (guards). Head: all pass.
- `test-workflow-trx-declarations.R`, `test-trx-ruv-designs.R`, `test-kit313-first-pass-cap-and-check.R`, `test-kit313-replay-091-records.R`, `test-workflow-omics-binding-steps.R`, `test-workflow-operation-registry.R`, `test-omic-norm-ruv-design.R`, `test-trx-norm-core.R`: same on both sides (the default request keeps today's declaration, identity and record).
- Expected to move: tests that pin the rendered transcriptomics normalisation tab (a radio is added): `test-gui-entry-transcriptomics.R` (already failing on base; its UI hashes change), `test-trx-norm-module.R` and `test-module-ci-trx-norm.R` where they pin UI. Anything else that moves is unpredicted and named as such.

Run 2 (I04): staging 09975b0a7 merged into kit-318; base = staging, head = the merged head; the new file, `test-workflow-trx-declarations.R`, the six moved files of the earlier dependents run, `test-kit314-batch-trx.R`, `test-kit129-run-path.R`, `test-trx-ruv-designs.R`, and R CMD check. Prediction: the new file is green; the others show the earlier messages apart from what staging itself changed; check findings identical on both sides.

## Note 2026-12-06: the four test-trx-norm-module.R pins (coordinator, r0.4)

The head run 47548941378 moved four tests, as predicted (the record outcome gains `ruv_estimation_counts`, so the outcomes digest changes). The pinned outcomes digests are updated in the file's frozen captures to the values the head run reported:
- "(b-trx) in process: an automatic run, then a reset after it": run and reset outcomes (lines 313, 389) `ed69a6f3...` becomes `0973aaea...`.
- "(b-trx) in process: a manual run (k 2, 10 %)": run outcomes (line 462) `ec85beb9...` becomes `a32317cd...`.
- "(b-trx) managed: an automatic run on the worker, its operations in order": outcomes (line 666) `ed69a6f3...` becomes `0973aaea...`.
- "(KIT-116 AX-10) managed: a refused run, then an automatic run...": compares to the managed frozen outcomes, so it follows the previous one.
Prediction for the I04 run: these four tests lose their new failing expectation; the 21 earlier failures of the file (stale output-name and states pins, present on base) stay identical.

## Note 2 2026-12-06: states digests, found by the I04 run 47551083365

The I04 run (reduced set, staging 322b4e76 against merged head 6f36262e) showed test-trx-norm-module.R at 88 passed / 21 failed on head against 93 / 16 on staging. The outcomes pins held; the five extra failures are the STATES digests of the same four tests (the legacy RUVs factors now come from upper-quartile counts, so the stored state digest changes). I had read these as stale on the earlier base: that was a misreading, they were moved by this change (r0.3), not stale. Pins updated to the values the run reported: automatic_reset run and manual run and managed run `bbcc8e91...` to `df988f28...`; automatic_reset reset `a87303d8...` to `7c18d701...` (lines 312, 388, 461, 665). The 16 failures that staging already has (output-name pins) are not touched.
Prediction for the head-only re-run of test-trx-norm-module.R: 93 passed / 16 failed, identical to staging's failures.

## Amendments and repair predictions 2026-12-06 (audit AUDIT-KIT-318-r04-20261206, coordinator rulings S01 to S07)

Amendment to Run 2 (audit S04 c): Run 2 named base `09975b0a7` and "the six moved files". The I04 run 47551083365 used staging `322b4e76` as base and the REDUCED set (new file, workflow-trx-declarations, kit314-batch-trx, kit129-run-path, trx-ruv-designs, trx-norm-module, gui-entry-transcriptomics, module-ci-trx-norm, workflow-operation-registry, workflow-omics-binding-steps; R CMD check on both sides): the full set was projected over the ceiling. The four files r0.3 moved (omic-da-module, omics-summary-core, omic-summary-module, module-ci-trx-da) and test-omic-norm-module.R were not in it; they are in the S03 run below. Note 1 and Note 2 above are void where they say to update the pins (S01).

Repair (one commit): S02 drops the outcome field `ruv_estimation_counts`; S01 reverts all eight digests of test-trx-norm-module.R to staging's; S05 a raw run's `trx_ruvs` step records the marker row with the value "raw" (variant declaration selected by `workflowRequestOperation` from the grid product), so the record shows the counts used; S07 stale texts.

Pins of test-trx-norm-module.R that still move on head (stored references, listed for the VAL-410 re-record; staging value to head value):
- states, line 312, "(b-trx) in process: an automatic run, then a reset after it", run states: `bbcc8e91...` to `df988f28...`.
- states, line 388, same test, reset states: `a87303d8...` to `7c18d701...`.
- states, line 461, "(b-trx) in process: a manual run (k 2, 10 %)": `bbcc8e91...` to `df988f28...`.
- states, line 665, "(b-trx) managed: an automatic run on the worker, its operations in order": `bbcc8e91...` to `df988f28...`; the "(KIT-116 AX-10) managed: a refused run, then an automatic run..." test reads the same pin and fails with it.
- outcomes, lines 313, 389, 462, 666: with the field dropped these are predicted to PASS again unedited (`ed69a6f3...`, `ec85beb9...`).
Predicted reading of test-trx-norm-module.R on head: 88 passed, 21 failed (staging 93 / 16): the five extra expectations are exactly the four states digests above (the automatic test fails twice, run and reset) plus the AX-10 test's use of line 665; the other 16 failures equal staging's.

S03 run (base staging, head the repaired kit-318; one request; files test-omic-norm-module.R, test-trx-norm-module.R, test-kit318-trx-legacy-estimation.R, test-omic-da-module.R, test-omics-summary-core.R, test-omic-summary-module.R, test-module-ci-trx-da.R; R CMD check on both sides). Predictions:
- new file: 0 failures on head (T9 now reads the marker value and the absence of the outcome field); on base: absent.
- test-trx-norm-module.R: as above.
- test-omic-norm-module.R: only the tests that read `omicNormFrozenUi$trx` move, because the radio changes the transcriptomics normalisation UI (test (a) and "KIT-110 W3 (D2)", the `html` and `inputs` captures; four trx norm UI checks already fail on staging, VAL-629 (1)); no other test of the file moves. Listed for VAL-410.
- test-omic-da-module.R (trx_refusals, trx_main, trx_managed), test-omics-summary-core.R (trx_main, trx_managed), test-omic-summary-module.R (trx_main, trx_technical, trx_managed), test-module-ci-trx-da.R (MCI-031.1): the stored-oracle expectations r0.3 recorded as moved against kit-314 (omic-da-module 181 to 192 failing expectations, omic-summary-module 31 to 34, summary-core and summary-module `study_parameters.txt` one line more per `trx_ruvs` step) move again, by the same amounts, against staging; no other expectation moves.
- R CMD check: findings identical on both sides.

## Prediction for the omic-norm-module re-check (2026-12-06, coordinator ruling after S03)

Staging moved after the S03 base-to-head comparison (VAL-643 (3), lipid and metab default design). kit-318 now contains origin/v0.9-staging 6f1102e7 (clean merge). Run: test-omic-norm-module.R only, base staging 6f1102e7, head the merge commit, no R CMD check. Prediction: on this file the lipid and metab captures are identical between base and head (same failing expectations, same digests); only the trx captures move, exactly as in S03: the trx `html` digest (both the test (a) capture and "KIT-110 W3 (D2)") and the trx `inputs` capture (gains norm-ruv_estimation_counts). Any lipid or metab move is reported, not repaired.
