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
