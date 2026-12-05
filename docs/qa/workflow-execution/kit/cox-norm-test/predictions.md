# Cox normalisation test: predictions (written before any send)

Owner authorisation: ledger VAL-651 (2). Design: `tickets/kit/audits/INVESTIGATION-cox-shift-20261206.md` section 6.
A declared post hoc diagnostic on the frozen Cox input. It replaces no KIT-296 number and adds no KIT-311 row.

## Cells (unit `cox-full`, route `prot_lfq`, RUV `none`, contrast H - L, seed 20261201)
- (i) Control: between-sample normalisation cyclic loess (variant N1, the shipped default). Must reproduce the counted human bias -0.476 and E. coli +1.227 (class mean error -0.358 on a gap of 1.585) within 0.01.
- (ii) Test: between-sample normalisation `none` (variant N2, forced input `norm_method = none`).
- Optional IonStar `ion1-full` with `none` as a negative control: NOT included. A single send is 2 cells + scoring; a VAL-54 re-send within the 4 core-h ceiling leaves no room for the second unit (ion1 script timeout 52 min alone).

## In-job aggregate (only this leaves the job)
Class mean of log2(H/L) before between-sample normalisation (state `protein_replicate_filtered`), for the scored human and scored E. coli classes, over the same tested rows as the scorer uses (scorer measure `truth_bias_prenorm`, with `truth_error_n_prenorm`). No per-feature values leave the job; the pre-normalisation matrix is written only to the private cell folder.

## Predictions with normalisation off (cell ii)
- Human mean error (null class): between -0.15 and +0.05.
- Unchanged features called: under 25 %.
- FDP: under 0.25.
- Recall at precision 0.95: reached, at 75 % or more.
- Pre-normalisation human mean log2(H/L): equal to cell (ii)'s human mean error to within 0.02.
- E. coli minus human gap 1.65 to 1.80; E. coli mean error -0.05 to +0.20.

## Refutation
Human mean error below -0.30 with normalisation off. Confirmation per VAL-651 (2): human bias within -0.15 to +0.05 and recall at precision 0.95 reached.

## Package commit and harness
Package commit for the run: `58b7ee69ac1b07bec8d36dfc2f74392bd513b0b3` (branch `cox-norm-test-run`), which is the counted run commit `1e223c96b` plus one harness-only commit. Why not staging: the harness (`docs/qa/workflow-execution/kit/kit-295`) exists only on the run branch, not on `v0.9-staging`, and the control must reproduce the counted cell on the counted package code, so `R/` is identical to `1e223c96b`.
Harness change (the smallest): (1) `k295-cell.R`, when `K295_PRENORM=1`, writes the `protein_replicate_filtered` matrix to the private cell folder; (2) `scorer/scorer-cell.R` adds the class mean error of that matrix as `truth_bias_prenorm`. The N2 variant already exists (`k295-cell.R` forces `norm_method = none`; the harness applies forced inputs by id suffix, so `normalization-norm_method` matches). Request tokens: `counted;units=cox-full;opts=none;n2=none`.

## Lifecycle
The proteomics input is shown to receive `none` by the cell's `analysis-record.json` (normalisation step, method `none`, provenance forced, not default) in the N2 cell, and `cyclicloess` / default in the control. A failure with no result is an instrument failure (VAL-54): fix and re-send, at most three times, each attempt recorded in `runs.tsv`. A valid result is not re-run.

## Ceiling
4 core-h in total, core-h = job-minutes x 4 / 60 (60 job-minutes). Script timeout 39 minutes as in the frozen request, score script 30 minutes.
