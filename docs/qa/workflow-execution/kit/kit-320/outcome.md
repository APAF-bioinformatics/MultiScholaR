# KIT-320 outcome (state at the merged-tree run; final numbers are in predictions.md, runs.tsv and spend.tsv)

## What shipped
The batch alone in the model (no RUV factors) forms each comparison's standard error by the exact per-feature step (`ruvExactContrastsFit`) in classic proteomics, DIA with limpa and
lipidomics/metabolomics. The RUV step that declares the batch writes `ruv_batch_se = "exact_per_comparison"` into the state under the replay marker `ruv_batch_se`; the DA reads
the state. Lipid/metab: the field is on assays without W only. Transcriptomics is not touched. Design `none` with a covariate formula stays approximate (VAL-657 (1)): record
label and one limpa report sentence.

## Reading in three categories (I-03)
- States, values, product identities: change only for batch states without W.
- Records and step provenance: every RUV step of classic, limpa, lipidomics and metabolomics computed at the current rule gains one fixed row (`ruv_batch_se`); provenance digests move
  (observed in Run 2: saved-da limpa W state, omic-norm-module legacy RUV; states, outputs and display identical).
- Replay of old records: bit-identical in states, values, record and step provenance (T4 surrogate with the DA, classic record-replay block).

## Dependents (grep-derived, merged tree)
The audit's 52 files (new file, KIT-314 x7, RUV and DA routes x10, record/registry/declarations x6, modules x7, frozen snapshots x2, report sentences and templates x3,
thresholds/counts/RUV support x5, KIT-312 x6, KIT-313 and KIT-315 x3, KIT-318 x2). Run 2 read 50 of them on the pre-merge tree: 44 same, 2 count-changed (kit314 classic and limpa),
4 message-changed (provenance digests; frozen snapshot), 0 new-failure.

## Deviations
- The base-built record artifact of r0.3 sections 4 and 5.1 is dropped (no cross-job artifact mechanism); covered by DA-before-replay in T4 and the classic block (coordinator, r0.4).
- G1 (c) rests on Run 2's field-by-field compare.
- Run 2 did not repeat R CMD check.

## Run 4 result (kit320-merged-b5a81fdf, run 47577262372): NOT as predicted for the new file
Jobs: tests success, check success (52 files, base and head). 464.9 job-min = 30.99 core-h, within the 34 ceiling of this run (3.01 left). Cumulative with the first pass 31.79: 62.78.

### New file on head: 105 passed, 4 failed, 3 errors (predicted 0 failed, 0 errors); base 66 passed, 35 failed, 4 errors
Fixed on head as predicted (fail on base, pass on head): T1, T2 (real dpcDE, I-04), T3 lipid and metab, T5 (and the names() checks, I-05), G2 (I-06 report source). G1 passes on both sides.
Unpredicted failures on head (each an instrument or test-code question, not a read of the shipped rule; nothing re-run, nothing edited):
- I-01 lipidomics and I-01 metabolomics ("the shipped declared route: RUV step, then DA, by value against the kernel under both rules"): error, `omics_ruv_factors_invalid`: "Error: ruv_factors holds no RUV factors for assay 'pos'". Identical on base and head, raised in `journey(TRUE)` at test-kit320-batch-exact-se.R:280, so the I-01 repair is not yet observed by value.
- T4 lipidomics ("a record made at the earlier rule (RUV and DA) replays bit-identical under the marker and writes no field; a new run records the row and the field"): 2 failures on head: `as.character(saved$replay$mismatches)` and `as.character(written$replay$mismatches)` expected `character()`, actual "lipid_ruv_corrected/summary".
- T4 metabolomics (same test name): 2 failures on head, actual "metab_ruv_corrected/summary" for `saved$replay$mismatches` and `written$replay$mismatches`. (Base: 4 failures each, so only half of the T4 omics failures are repaired by the rule; the remaining mismatch is in the replay summary of the RUV step.)
- T4 classic ("a batch_in_model record made at the earlier rule replays to the same states and writes no field; a new run records the row"): error, `workflow_operation_parameters`: operation "normalization-ruv" is missing parameter "auto_percentage_min", "auto_percentage_max", "separation_metric", "k_penalty_weight", "adaptive_k_penalty", "ruv_percentage", and "ruv_k" (raised by runSavedOperation; same on base).
- T5 on base errors at `ruvBatchSeInForce()` as predicted.
Consequence: I-02 (T4 replay of old records) and I-01 are NOT confirmed on the merged tree; whether the T4 omics mismatch is a shipped-rule defect (the earlier-rule summary changes under the marker) or a test construction defect is not decided here. This needs the owner/auditor before any correction (correction pass budget rule: one pass).

### Other files (not new file): as predicted
46 same, 4 message-changed, 2 count-changed, 0 new-failure, 0 fixed, 0 only-on-head, 0 compare-error. Tests 15193 passed/638 failed/3 errors (head), 15148/669/4 (base).
- count-changed (+3 each, edited expectations, both pass): test-kit314-batch-classic.R 55 -> 58; test-kit314-batch-limpa.R 28 -> 31.
- message-changed, failing on both sides with the same counts, provenance digests only: test-workflow-saved-da.R (753/198), test-omic-norm-module.R (544/95), test-workflow-omics-binding-steps.R (57/2).
- test-workflow-omics-declarations.R: same (43/25 both), move not observed.
- test-kit318-trx-legacy-estimation.R, test-workflow-trx-declarations.R: same.

### R CMD check and install
Base and head identical: 0 errors, 3 warnings, 3 notes (check exit 0); findings identical 6, only on head 0, only on base 0; "checking whether package can be installed ... OK" (install DONE) on both sides.

### Stored references that moved (not edited; re-record at VAL-410)
- test-workflow-omics-binding-steps (KIT-094 snapshot): lipid and metab step 9 gains one fixed row (ruv_batch_se).
- test-workflow-saved-da (KIT-112 W1 (a), W2): DIA_LIMPA limpa provenance digest.
- test-omic-norm-module: lipid and metab manual and automatic (RUV) provenance digests.
- test-workflow-omics-declarations (KIT-073): predicted, not observed.
