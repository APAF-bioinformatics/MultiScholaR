# cox-upstream: predictions before any send

Diagnostic after VAL-655 (cyclic loess refuted as the cause of the Cox human shift). Post hoc, declared as such; replaces no KIT-296 number. Committed before the request is sent.

**Purpose.** Locate the stage at which the unchanged human class of Cox (unit `cox-full`, route `prot_lfq`, RUV none, contrast H − L) acquires its offset of about −0.48 log2 (E. coli about −0.35 below log2(3)).

**Bindings.** Package code = counted commit `1e223c96b` plus harness-only commits on branch `cox-upstream` (from `cox-norm-test-run` 34e5bd1b1): `kit-295/k295-cell.R` writes every state's matrix to the private cell folder when `K295_UPSTREAM=1`; `kit-295/counted.R` calls `cox-upstream/upstream.R`, which writes `upstream-aggregates.tsv`. `R/` untouched. Cells: the two of cox-norm-test (`none` with cyclic loess, N1; `none` with normalisation none, N2). Same input, seed and request shape as `cox-norm-test-a4`.

**Output.** Counts, class means, medians and quartiles of log2(H/L) = mean of log2 over the H samples minus mean over the L samples, per class (`human_scored`, `ecoli_scored`, not scored by exclusion reason, no truth row), on three row sets (at least 1 value per group; at least 2 per group; the keys DA tested). Stages: deposit `LFQ intensity`, deposit `Intensity`, deposit `iBAQ` (file rows without Reverse or Contaminant mark, keyed by `id`); after `importMaxQuantData`; every state of the cell's history; `matrix_pre_ruv`; `matrix`; the DA log2FC; the difference DA log2FC minus the group-mean difference of `matrix`. Also per-sample offsets (median of value minus row mean over complete rows) by class. No feature-level value leaves the job.

**Ceiling.** 4 core-h, one correction pass (a mechanics failure with no result may be re-sent under a new name; a valid result is not re-run). Expected about 1 core-h per send.

**Reference.** VAL-655: DA human mean error −0.495 (N2), −0.476 (N1); E. coli mean error −0.340 (N2), −0.358 (N1). The scorer's `truth_bias` is a mean (`scorer-lib.R`, `scTruthAccuracy`), so means are compared with it; medians are reported beside them.

## What each candidate predicts (human_scored, DA tested keys, N2 cell unless stated)

| Candidate | Deposit `LFQ intensity` | After import | States up to `matrix` | DA log2FC | DA − group-mean difference |
|---|---|---|---|---|---|
| (a) the deposited values | mean between −0.55 and −0.44; median negative, below −0.30 | equal to the deposit within 0.03 | every state within 0.03 of the deposit | −0.495 (known) | 0 (max abs under 1e-6) |
| (b) the import | mean within ±0.15 of 0 | at or below −0.30 | as after import | −0.495 | 0 |
| (c) the filters | on rows with at least 1 value per group, median within ±0.15 of 0; either the DA-tested subset of the deposit is at or below −0.30 (selection), or two consecutive states differ by more than 0.10 | within ±0.15 on its own rows | a step of more than 0.10 at one filter | −0.495 | 0 |
| (e) the DA step | within ±0.15 | within ±0.15 | `matrix` within ±0.15 | −0.495 | not 0: mean near −0.5, or sign pattern reversed |

(d) the truth frame is read from code and from the same table:
- direction: `ecoli_scored` median positive at every stage means H is the 30 µg mix, as the truth assumes; negative would mean a reversed truth;
- expected values: the `truth` rows must read 1.585 for `ecoli_scored` and 0 for `human_scored`;
- species assignment: a `human_scored` class contaminated by E. coli rows would show an upper quartile above +0.5; a clean class has both quartiles within about 0.3 of its median;
- frame: under the equal-total-load reading of KIT-161 5.3.2 (70 against 90 µg loaded alike) the deposit would centre human at −0.363 and E. coli at +1.222, a gap of 1.585. A deposit at about −0.48 and +1.23 (gap about 1.7) fits neither frame exactly.

**Descriptive only, no prediction that decides.** Deposit `Intensity` and `iBAQ` (not normalised between runs by MaxLFQ). If their human class sits clearly nearer 0 than the `LFQ intensity` one (by more than 0.2), the offset was introduced by MaxLFQ's own normalisation (the paper's stated cause: "the non-changing population was centered not exactly at zero but at slightly negative values"); if they sit at the same place, it was already in the summed intensities (loading). `Intensity` carries the un-normalised loading of 24 fractions per sample, so it can also sit anywhere; hence no decision rests on it.

**My expectation, stated now:** (a). The paper says so in words; VAL-655 showed normalisation off leaves −0.495; import, filters and DA contain no step that moves a sample's location (code reading). Expected per-stage human means on the tested keys: −0.47 to −0.52 everywhere.

**Lifecycle of the instrument.** The state dump is observed when `upstream-aggregates.tsv` holds, for each cell, one stage per state of the history with n > 0 for `human_scored` on `da_tested_keys`; a stage row with rowset `error`, or `upstream-error.txt`, is an instrument failure with no result (VAL-54), not a finding.
