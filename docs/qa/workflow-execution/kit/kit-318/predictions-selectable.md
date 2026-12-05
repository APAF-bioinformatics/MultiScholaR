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
