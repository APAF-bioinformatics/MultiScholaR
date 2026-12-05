# KIT-314 Part B: lipidomics and metabolomics batch options (VAL-561), predictions committed before the requests

Scope (coordinator plan approved 2026-12-05, engineering ceiling 155 core-h, spent 99.66 before this slice): lipid/metab offer `batch_in_model` and
`groups_all_features_batch` under the same test-features gate as proteomics and transcriptomics. `batch_options = FALSE` on the lipid/metab table ends.
Skip (`none`) stays pre-selected. A supplied control list closes both rows with the reason. Every driver sets `ruv_design` explicitly (F-08).

Wiring: `runOmicsRuvFactors(ruv_batch_column=)` and the k limit n - rank([groups, batch]) - 1 (`ruv_k_above_limit`); `applyOmicsRuvFactorsToDaInput`
puts the batch term after W and applies the per-feature rule (reason "batch not estimable for this feature"); `omicsRuvOperation(batch=)` selects the
declaration variant that declares `ruv_batch_column`; DA method codes `limma_ruv_factors_batch_exact_se` and `limma_ruv_batch`. Existing designs keep
their records, parameters and hashes (the batch field is added only when non-NULL).

Parse check before any request: `parse()` of every file of R/ and of the kit314 and omic-norm-ruv tests, run locally (parse only): all parse.

## Predictions

| Request | Tests | Base | Predicted base | Predicted head |
|---|---|---|---|---|
| new file | test-kit314-batch-omics.R (8 test blocks), base-file branch kit-314-base-file-o = 53ab6227 + this file only | 53ab6227 | fails by name: the table, request-variant, step-parameter and DA-method blocks (unknown ids, no `ruv_batch_column` argument, no variant); the T8 supplied-list block and the Skip assertions pass | 0 failed, 0 errors |
| merged-head pass | dependents (RUV/DA/run-path files incl. test-omic-norm-ruv-design.R, test-kit314-batch-options.R, test-kit315-*, test-kit312-*, test-kit294-*, test-kit129-run-path.R), install, R CMD check | 53ab6227 | n/a | no new failure; the lipid/metab count expectations of test-omic-norm-ruv-design.R and test-kit314-batch-options.R change as edited; R CMD check the same findings on both sides |

Any test that fails on the head is matched to the slice it reads before it is named a regression. Counted cost: new-file pair about 1-2 core-h; merged-head
pass about 25-30 core-h (dependents 8 shards, check both sides).

## Result of the new-file pair (run 47431729432) and the one correction
Base 7 passed, 15 failed, 6 errors (fails by name as predicted). Head 117 passed, 4 failed: only the per-feature rule block (both omics, both expectations): nothing was
flagged. Cause (product defect, found by the test as designed): `applyOmicsRuvFactorsToDaInput` read `attr(x, "assign")` after `x <- x[common, , drop = FALSE]`, which
drops the attribute, so the batch columns were empty and the rule returned no feature. Correction: the assignment vector is read before the subset
(`x_assign`). Prediction for the re-send: base unchanged (c2e712a7), head 121 passed, 0 failed. This is the one correction of the result.

## Re-send of the pair and the merged-head pass (instrument defect, no result for the fix)
Runs 47433872342 and 47433868709 (head 86aa0f89) did not carry the fix: the `git add` of R/func_omics_ruv_factors.R ran from the wrong directory and failed, so the commit held only
records. The identical 4 failures are therefore not a result of the correction. Mechanics failure, no result: re-send of both requests at the commit that holds the fix
(the in-flight merged-head run 47433868709 is cancelled, it tests a head without the fix). Predictions unchanged: head 121 passed, 0 failed; merged-head as the table above.

## Result of the merged-head pass (run 47436156151, head 6f4ee28f, base 53ab6227 = staging without KIT-313) and its one correction
66 files: 59 same, 5 only on head (the kit314 files), 1 count change (test-omic-norm-ruv-design.R 1153 to 1244, the added expectations), 1 new failure, and 1 error in a kit314 file.
R CMD check: the same 6 findings on both sides (0 errors, 3 warnings, 3 notes), none only on head. Install and both builds clean.
- test-kit315-lipid-metab-ruv-panel.R T10 (4 expectations): `omicNormRuvMarkTable(table, FALSE, TRUE)` is positional in KIT-315's test: staging's order is (table, technical, controls). My merge put `batch` third, so
  the TRUE reached `batch`. Defect of mine, the public (internal) argument order of staging was not preserved. Correction: the order is (table, technical, controls = FALSE, batch = NULL); the callers use names.
- test-kit314-batch-options.R T8 (1 error): the test still named the argument `supplied`, which the merge renamed `controls`. Correction in the test.
Re-send (affected files only, base 53ab6227, the same staging base): test-kit315-lipid-metab-ruv-panel.R, test-kit312-correction-pass.R, test-kit312-gui-control-list.R, test-kit314-batch-options.R,
test-kit314-batch-omics.R, test-kit314-batch-declaration.R, test-omic-norm-ruv-design.R, test-omic-gui-config.R, test-kit304-prot-ruv-default.R. Predicted: 0 failed on head in every file, nothing new against base.

## Result of the affected-files re-send (run 47446777812, head f82fdf8e)
Clean under the rule: 9 files, 3,931 passed, 0 failed, 0 errors; kit315 224, kit312 44 and 68, omic-gui-config 1,911 and kit304 82 unchanged; kit314 files 111, 121 and 126; test-omic-norm-ruv-design.R 1153 to 1244
(the added expectations). Engineering spend of this slice about 46 core-h (total about 146 of 155): new-file runs 4.4, merged-head pass 36.7, affected files 5.0.
