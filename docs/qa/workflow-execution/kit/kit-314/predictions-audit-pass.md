# KIT-314 correction pass after AUDIT-KIT-314-impl-20261205 (predictions, committed before the requests)

Budget (coordinator): engineering ceiling 155 -> 185 core-h for this one pass. Package files changed: R/func_prot_norm_optimization_helpers.R, R/func_prot_da_model_stats.R, R/func_prot_da_model_methods.R,
R/func_omics_ruv_factors.R, R/utils_workflow_trx_declarations.R, R/utils_workflow_dia_products.R, R/utils_workflow_omics_declarations.R, R/utils_workflow_analysis_record.R,
R/func_general_ruv_factor_count.R, R/utils_omic_gui_config.R. Parse check of every R/ file and the edited tests: all parse.

## Package findings
- F3 (landing): the batch is read as a factor of trimmed labels (`ruvBatchFactorDesign`) wherever a model is built for it: classic kernel `runProtRuvModelContrasts` and `protRuvBatchModel`, limpa `design_for_dpcde`,
  lipid/metab `applyOmicsRuvFactorsToDaInput`, trx `trxDaModelMatrix`. Test per kernel (test-kit314-batch-audit.R): batches coded 1, 2, 3 equal the text-coded fit and a hand `lmFit(~ 0 + group + factor(batch))`;
  df and the k limit match the fitted model (classic: fit df = declaration residual_df = 12 - rank 4 = 8, limit 7). Fail-first: base-file branch = 0dc035e08 (code before this pass) + the new file.
  Predicted base: the F3 blocks, F4, F10 and F11 blocks fail (the helper and field do not exist; numeric batch fits one column; the combined option is open with technical replicates; the automatic k falls back);
  the load smoke, the replay block and parts of the record block pass or error on the missing helpers. Predicted head: 0 failed.
- F4: `ruv_batch_levels` (sorted trimmed labels joined by `;`) beside `ruv_batch_column` in `RUV_DESIGN_RECORD_FIELDS` (NA when no batch; the 0.9.1 set excludes both) and written in the four families' saved records.
- F5: tests in the new file: classic batch alone against a hand fit (numeric, text and blank coding), a 0.9.1 record read back from stored JSON with its summary text, a batch step replayed through the request.
- F10: `groups_all_features_batch` takes its parent's `needs` in limpa and lipid/metab (classic has none).
- F11: in lipid/metab an estimated k above the batch limit refuses the step (`ruv_k_above_limit`); no fallback to the batch alone. F15: the technical-replicate message counts W columns by `length(w_names)`.
- F9 and F6: the KIT-313 merge is prepared on a scratch branch and not landed; the merged-head pass with every ticket-named dependent follows its resolution.

## Simulator findings
- **F1.** Arm 7 has no batch in its model: its limit is the package's n - g - 1 (9 in a 12-sample, two-group cell), not the batch limit. `k314GuardK` now guards arm 52 only, in S1 to S4 alike. **Correction of the ticket
  5.2 sentence** ("the extended k limit refuses k for arm 7's or arm 52's factors"): it reads "for arm 52's factors". **The earlier BM refusals of arm 7 (S1 20 of 20, S2 2 of 20) were an instrument artifact** of
  that guard, not a property of BM; BM stays as specified. The pilot figures for arm 7 in BM are void; arm 52 refusals stand as before. Question for the coordinator on the frozen decision table: the guard change does
  not move any frozen threshold, arm 7 now runs where the package runs it and arm 52 keeps the batch limit; arm 52 against arm 7 in BM no longer reads H by construction. No decision is taken here.
- **F2.** `K124_FIRST_RUN` is set from argument 6 inside `k314Run`. The pilot's run columns: S1 and S3 9001-9020 (confirmed from the tables); **S2 ran counted run numbers 1-20** (seeds 100000 + 10000 x index + run, run
  1-20, in every cell). Decision (coordinator): those 20 seeds per cell are declared seen and never counted; the S2 counted runs start at run 21. pilot-projection.md, runs.tsv and the BM note are corrected.
- **F8.** The harness base is pinned to commit 4c4a3c107aa82ffb2a9fdd66a3a520174068d2fb of kit-313 (its harness files are identical to those at origin/kit-313 2929d584); the sha256 of the five base files and of the
  patched run copy are appended to every run's meta file.
- **F7.** S3's direct-call row is now an independent hand edgeR fit (`glmQLFTest` on `~ 0 + group + batch`), p-value difference within 1e-12; the hard-coded TRUE is gone. **B1 (arm 51 equals arm 17) cannot fail in S1 and S3**:
  both arms run the same package kernel by construction (S1, the pre-run decision; S3, `trxDaFit` in both); the row is an identity by construction there and is not evidence of an independent fixed-batch fit. S2 and S4 compare
  different routes.
- **S4 lifecycle (run 47451199663, head 0dc035e08): 19 of 20 rows passed** (completion, forced failure through to the end, unknown cell, BN aliased, arm 51 against the metab route 0). The failed row, B1 arm 51 against arm 17
  (largest difference 35 in a measure), is read as a rule difference, not a route defect: on the complete subset (no missing values) the two rows are equal; on the full subset arm 17 (the harness's `daKernel`) leaves out every
  feature that cannot estimate all coefficients (262 features) while the package's per-feature rule keeps a feature whose contrast stays estimable (297). Pre-run decision: S4's B1 identity is read on the complete subset at 1e-12;
  the full-subset difference is the stated rule difference. Arm 17 is not used in the decision table.
- **F12.** C0-k314 (= B0's generator and layout) and S8-k314 (= B1 on other seeds) are dropped from the run cells (indexes 39 and 42 unused). **F13.** BN and BA call the package's `assertProtRuvBatchEstimable` for every seed
  (column `refusal_class`), not one restated declaration.

## Requests (this commit; nothing counted)
New-file pair (base-file branch kit-314-base-file-ap = 0dc035e08 + test-kit314-batch-audit.R), the affected files (kit314 batch files, omic-norm-ruv-design, kit315, kit129-run-path, the integration input files, base 53ab6227),
and the lifecycle of S1 to S4 with lifecycle seeds only (9001-9005). Predictions: lifecycle all rows pass (S4's B1 row on the complete subset); no counted request.

## Result of the correction pass (heads bc50d6d7, 7f679cd2, d375825c)
- Lifecycle S1-S4 pass 20 of 20 at the one-level fix (runs 47456975550, 47455051753, 47456979389, 47454847451); no change to how the frozen decision table reads from F1 (only arm 7 BM refusals are void; BM stays).
- New-file pair 47454960195: head 73 passed 0 failed, base 28 passed 15 failed 4 errors (every F4, F5, F10, F11 test and the one-level test, and the F3 tests of classic, transcriptomics and lipid/metab, fail on the base first; the F3 limpa test did not (balanced batch, no W, logFC only: audit N-03), it is rebuilt in the repair pass). One earlier head failure (47452908072) was my test comparing trx design column names that differ by label: test mechanics, fixed once.
- Affected files 47452888826: no new failure; 23 failures exist on base and head alike in 3 files outside this ticket.
- Pass spend about 19.7 core-h (runs.tsv, spend.tsv); engineering total about 165.7 of 185. The merged-head pass (F6) after the F9 resolution costs about 37 core-h (47436156151: 36.7): it does not fit under 185.

## Repair pass after the closure re-check (Addendum 1): predictions before the runs
- N-04: `resolveProtRuvModelInput` builds its model on the trimmed-factor design; the new test (numeric batch, technical replicates, `ruvUnitResidualDf` mocked to read the model) sees 4 columns on the head and 3 on the base.
- N-05: `ruvBatchLevelsText` sorts with `method = "radix"`; "A;B;a;b" in every collation. On the base it is locale-ordered (en_US gives "a;A;b;B"), so the test fails on the base when the runner's collation is not C.
- N-03: the limpa test uses an unbalanced batch with W1 in the model and compares logFC and raw_pvalue with a hand fit; it must fail on the base (numeric batch is one linear column, the raw p-values differ by the residual df). If it passes on the base the claim stays open.
- F5 gaps: the stored-record test reads two stored JSON files (fixtures/kit314-record-091.json and kit314-record-batch.json) through the summary reader; the limpa and trx variant replay compares the declaration and the parameters. Limits: the DIA summary reader is the one exercised; omics and trx readers are covered in the F6 pass.
- N-01: S4's comparators are package-route arms: arm 1 = `runLipidsDA` without factors, arm 7 = `runOmicsRuvFactors("groups_all_features", k = E, "user")` then `runLipidsDA` (a refusal scored as arm 1), arm 17 = the package batch_in_model route on the true labels. B1 (arm 51 against arm 17) is therefore read on the full subset again, and holds by construction as in S1 and S3; that is the same route, so the independent evidence in S4 is the metabolomics cross-check (`direct_diff`). If P1 (power at arm 17) or any class fails on S4's pilot or counted run, it is a result.
- N-06: the S1 and S2 check "arm 51 equals an independent direct call" is renamed "a repeated call of the same route (same kernel, not independent)"; the S3 and S4 checks keep the word.
- N-07 (diagnosis only): the 23 `trx_edge_12` manifest failures are not a stale digest in a commit. `trxDeclReference` (tests/testthat/helper-workflow-trx-declarations.R:34) checks the regenerated corpus manifest against the KIT-040 store; on GitHub runners only truth.json differs (KIT-134 B-01), and KIT-129 fifth pass (commit 121e526d3) added the opt-in `MULTISCHOLAR_TRX_MANIFEST_NOTE=1` that lets those tests reach their assertions. A request that does not set it fails the 23 tests on base and head alike. My requests set `env: {}`. The affected request of this pass sets it; the F6 request must carry it.

## VAL-590 changes (before the lifecycle re-run at 68b07cfd)
`k314Run` writes `<sim>-refusal-rates.tsv` (cell, arm, runs, refused, refusal_rate, not_applicable_one_batch_level, full subset). S4's arms 7 and 17 return a refusal as a refusal (status refused, scored as arm 1 downstream) instead of falling back to arm 1's tables. Prediction: the four lifecycles still pass 20 or 24 of 24 rows; the S1 lifecycle's BP25 cell refusal rows for arm 52 appear in the rates file; arm 7 shows a rate of 0 in S1 BM wherever the package does not refuse it.

## Results of the repair pass (heads 47b5ba45, 9214d9be, beb6e56d)
- N-03: the rebuilt limpa test fails on the base and passes on the head (47461861679, 47463673466). The F5 limpa and trx variant-replay test passes on the base as well: it guards the replay, it is not fail-first evidence.
- N-04: the unit df check sits on the factors path; the test builds a state that carries W (5 model columns on the head, 4 on the base); one test-mechanics correction (the first version never reached the check).
- N-05: the radix test fails on the base because the helper `ruvBatchLevelsText` is absent there (the base file has no helper), not because of locale order; on the head it passes under the default, C and en_US.UTF-8 collations. N-06: the check label is renamed; the two S4 lifecycle runs are in runs.tsv and spend.tsv.
- N-01: S4's arms 1, 7 and 17 are package-route arms; B1 (arm 51 = arm 17) holds on the full subset in the S4 lifecycle (24 of 24). Pilot 47463676456: 4.4 core-s per cell-seed, no refusal, no crash. P1 on counted S4 is a result, not repaired.
- N-07 (diagnosed, not fixed): with MULTISCHOLAR_TRX_MANIFEST_NOTE=1 the 23 trx tests reach their assertions and pass (47461847110).
- VAL-590: refusal-rate files written by all four lifecycles; ticket 5.2 and the BM note corrected.
- Pass spend: 21.3 core-h (runs.tsv), engineering total about 187 of 210.

## Repair pass 2 (Addendum 2): N-09 and record lines
- N-09: S4's `view$base` (the table a refused seed is scored with, and the first-pass source) is now the package-route arm 1 (`runLipidsDA` without factors), as S1, S2 and S3 score a refusal with their own arm 1. The S4 lifecycle checks, in `complete`, that the fallback table equals arm 1 row by row on the full subset (k314-fallback-check.tsv, difference 0). It is verified in the F9 lifecycle-of-record run; no separate request. The S4 pilot 47463676456 ran before 68b07cfd and before N-09: its rate stands, its lack of refusals in arms 7 and 17 proves nothing.
- R-7: the refusal-rate file's non-zero path (a refused row, the one-level count) is not yet exercised: the lifecycles show 0 everywhere.
- F6 request requirements: `MULTISCHOLAR_TRX_MANIFEST_NOTE=1` in the request env; name the three pre-existing failures of test-prot-ruv-factors-in-model.R ("an object without the declaration is tested exactly as today": `result$contrasts_results`, `result$da_model` and `w_result$contrasts_results` (row-name order), identical on base 53ab6227 and head); repeat that file on the merged head and compare.
- Budget: engineering ceiling 235 core-h (F6 plus the F9 lifecycle); spent about 187.

## F9/F6 merged-head pass at 81239a7f (kit-314 = staging b51b7ba1 with KIT-313 landed, plus KIT-314): predictions before the runs
- Merged-head pass (base = staging b51b7ba1, head = 81239a7f; env MULTISCHOLAR_TRX_MANIFEST_NOTE=1; install, R CMD check both sides): the KIT-313 guards (T5, T6b, A to B, F4 in test-kit313-first-pass-cap-and-check.R, test-kit313-replay-091-records.R, test-kit129-run-path.R) pass on both sides; the only failures on either side are the three named in test-prot-ruv-factors-in-model.R (`result$contrasts_results`, `result$da_model`, `w_result$contrasts_results`), identical on both; every test-kit314-* file is only-on-head and passes; test-omic-norm-ruv-design.R and test-kit315-lipid-metab-ruv-panel.R change in count only; no new failure; R CMD check shows no new finding.
- New-file pair (base = staging + audit test and fixtures 2c0c0e62): head 90 passed 0 failed; base fails as in run 47463673466.
- Lifecycles of record S1-S4 at the merged head, seeds 9001-9005: S1-S3 20 of 20, S4 25 of 25 including the N-09 check (the table a refused seed is scored with equals arm 1, difference 0).
- A DIA replay of a first-pass record (test-kit313-replay-091-records.R) and of a batch record (the F5 replay tests in test-kit314-batch-audit.R and test-workflow-analysis-record.R) are in the pass.

## Results of the merged-head pass at 001e3a5e (runs 47486036614, 47486038714, 47486027964, 47486030075, 47486032282, 47486034575)
- Merged-head pass: head 15,081 passed 407 failed, base (staging b51b7ba19) 14,432 / 400; same 38, new-failure 0, message-changed 3, count-changed 1. R CMD check identical (0 errors, 3 warnings, 3 notes). The 7 only-on-head files (test-kit314-batch-*) pass. The 3 named test-prot-ruv-factors-in-model.R failures are identical on both sides. test-omic-norm-ruv-design.R changes in count only. About 400 failures are pre-existing on staging in 10 files.
- KIT-313 guards ran and pass on both sides, identical counts (compare.tsv): test-kit313-first-pass-cap-and-check.R 250/0 (T5 at line 482, F4 at line 511); test-kit313-replay-091-records.R 26/0 (T6b, T3 table A to B); test-kit129-run-path.R 825 passed, 0 failed, 1 skipped (same on base; KIT-313 T6b, T3 table A to B and T5 tests, lines 1767-2072).
- New-file pair: head 90/0, base 4 passed 6 failed 12 errors. Lifecycles of record: S1, S2, S3 20 of 20; S4 25 of 25 including N-09 (difference 0).
- Deviation from the prediction: the frozen builder UI digests fail on head only. omicDesignFrozen$builder, $trx_builder, $metab_builder (test-omic-design-module.R) and w6ProtDesignFrozen$builder (test-prot-04b-design-server-shared.R) change because Part A adds the batch controls to the builder UI. The frame digests fail on the base as well and are not new.
- Status: correction pass approved by the owner 2026-12-05 and applied (four builder digests refreshed, precedent 428d5f846); targeted re-run pending.
- Spend of this pass: 39.07 core-h (runs.tsv); engineering total about 226 of 235.

## Closure re-check 3 repair (N-10, N-11, N-12, N-13): record paragraph and predictions
- N-11, every difference of the merged-head pass at 001e3a5e, 13 files. Ten fail identically on the staging base b51b7ba1 and are not KIT-314's: test-omic-da-module.R (181), test-omic-norm-module.R (89), test-omic-enrich-module.R (59), test-omic-summary-module.R (31), test-omics-summary-core.R (28), test-omic-design-module.R (6, the lipid, metab and trx frame digests), test-prot-ruv-factors-in-model.R (3, the named ones), test-prot-04b-design-server-shared.R (1, the proteomics frame digest), test-dia-limpa-ruv-rules.R (1) and test-kit127-omics-ruv-factors.R (1) (the last two: legacy DA digests, M29). Three are message-changed by KIT-314: test-omic-design-module.R (6 to 12) and test-prot-04b-design-server-shared.R (1 to 2), the four builder UI digests, caused by the optional batch input of Part A, refreshed in 32bd37bd with the owner's approval of 2026-12-05 (precedent 428d5f846); and test-omic-norm-module.R (89 on both sides, the norm tab's test-id and HTML digests change because the batch presets enter `omicNormRuvPresets`; they fail identically on the staging base, so they are left for the VAL-410 re-record; `omicNormRuvPresets` is not changed).
- Digest re-run 47492633552 (head 32bd37bd, the two files, env set): 154 passed 6 failed and 46 passed 1 failed; the 7 failures are the frame digests (lipid, metab, trx, proteomics) that fail identically on the staging base; the four refreshed builder digests pass. 1.21 core-h.
- N-10: `record()` in `computeProtRuvModelFactors` and the `ruv_design` list of `trxChooseRuvDesign` add the batch names only when a batch is declared. Prediction: the new guards (test-kit314-batch-classic.R "N-10 classic", test-kit314-batch-trx.R names checks) fail on 001e3a5e and pass on the repaired head; every other file as in 47486036614.
- N-12: the test "(KIT-314 N-12) classic proteomics ... groups_all_features_batch saves, reopens and replays" in test-kit129-run-path.R passes on the base 32bd37bd and on the repaired head. It cannot fail first: the replay of a batch step already works on the unrepaired code (the N-10 defect changes names, not states), so the test is a guard that closes the F6 gap, not fail-first evidence.
- Pass: base 32bd37bd plus the new tests, head the repair, env MULTISCHOLAR_TRX_MANIFEST_NOTE=1, new-file pair plus test-kit313-*, test-kit314-batch-classic.R, test-kit314-batch-trx.R, test-kit129-run-path.R, test-trx-ruv-designs.R, test-workflow-analysis-record.R, test-prot-ruv-factors-in-model.R. The lifecycles at 001e3a5e stay valid (no value the harness reads changes).

## Results of the N-10/N-12 repair pass (47493383381, head 812a5729, base 2a55d263 = 32bd37bd plus the new tests)
- As predicted. The N-10 guards fail on the base and pass on the head: test-kit314-batch-classic.R 53 passed 2 failed -> 55/0, test-kit314-batch-trx.R 38/3 -> 41/0. Every other file is the same on both sides: test-kit314-batch-audit.R 90/0, test-kit313-first-pass-cap-and-check.R 250/0, test-kit313-replay-091-records.R 26/0, test-kit129-run-path.R 831 passed 1 skipped (825 plus the N-12 replay test, which passes on both sides), test-trx-ruv-designs.R 373/0, test-workflow-analysis-record.R 353/0. test-prot-ruv-factors-in-model.R keeps its 3 named failures, identical on both sides. Verdicts: same 7, fixed 2, new-failure 0, message-changed 0, count-changed 0.
- Cost 9.38 core-h; with the digest re-run (1.21) the closure-re-check-3 repair costs 10.59 core-h. Engineering total about 237 of 255.
- The lifecycles at 001e3a5e stay valid: the repair changes which names a product list carries, no value the harness reads.
