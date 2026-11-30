# KIT-291 L1: the blind lifecycle, predictions and enumerated outputs (11.3), committed before any request

Written 2026-12-01 before L1 was sent. The run is blind (`K188_LIFECYCLE=1`): every estimand column of the rows is written NA (`BLIND`, with
`s5w`), the rows' SHA-256 is recorded, and the per-feature extreme-error table is not written. The predictions are structural: they name checks
and counts that do not depend on a blinded estimand. A prediction not met is an unpredicted verdict: stop, hand back.

## What runs

- Package commit: the bound commit named in `runs.tsv` (the guard code, KIT-188's scripts and rows, `sim-k291.R`, `score-k291.R`).
- Data sets 401, 402, 403 of L12 and of M12; all six scenarios; masks none, VD 5 %, VD 20 % (18 conditions per data set and cell). One request per
  cell: `K188_JOBS=k291`, `K188_LIFECYCLE=1`, `K188_WORKERS=4`, `OMP_NUM_THREADS=1`; `K291_D_MIN=3`, `K291_C_MAX=2` (the lifecycle's own thresholds:
  the grid's middle values; the calibration sets the declared ones). No `K291_RUNSET`: every condition runs.
- Per condition: one design B journey (GA's route once, then the declared DA three times: G0 `"report"`, G1 `"residual_df"` at 3, G2
  `"variance_inflation"` at 2), the oracle journey, a single-DA journey with no guard (G-B 1, X1), the reversed-order journey G1, G2, G0 (G-B 2),
  and on data set 401 a single-DA journey per guard arm (G-B 3).
- Then `replay-l1.R`: G0's non-estimand columns against KIT-188's L1 rows (the early replay of 11.3).

## Enumerated outputs (under the request's `out` directory)

| File | Content |
|---|---|
| `rows/l-<cell>-401-403-l1.tsv.gz` | the rows: arms G0, G1, G2 and OR, scoring set T, one per family; L12 432 rows, M12 648 rows if no journey fails (3 data sets x 18 conditions x 4 arms x 2 or 3 families) |
| `diag/grid-<cell>-401-403-l1.tsv.gz` | the grid counts over all features per condition and family (L12 108 rows, M12 162); the columns that depend on an error are absent; no `extreme-*` file |
| `checks-<job>.tsv`, `checks-<job>-start.tsv` | the checks X1, X2, X2_k0, X5, X9, G-B1, G-B2, G-B3 (data set 401), G-B4, G-B5, G-B6, G-B7, P_columns, P_g0_zero, G-B_journey, and the KIT-188 route checks E3, E4, E12 |
| `timing-<job>.tsv`, `status-<job>.tsv`, `provenance-<job>.json` | per unit seconds and error; statuses; the run's provenance and the tables' SHA-256 |
| `replay-l1r.tsv` | G0 against KIT-188's L1 GA rows, per column |
| `console.txt` | the console |

## Predictions

1. **Completion.** Every unit completes with no `unit_completed` failure; six units per request pair (three per cell); the parent exits 0.
2. **X1.** Passes in every condition whose journey reached its DA calls: the single-DA journey's table equals G0's on assay, comparison, feature,
   logFC, t, p, q and bh, byte for byte; its model record names no `ruv_w_guard`; G0's does.
3. **X2.** Passes wherever it applies: a guard arm that moved no feature gives G0's table; an assay with k = 0 gives equal tables across G0, G1 and G2
   (`X2_k0`); a condition with k = 0 in every assay gives three equal tables (`G-B6`).
4. **X5.** Passes in every condition at the none mask: G1 and G2 move no feature. The rows' `w_off_df` and `w_off_vif` are 0 for G1 and G2 at none.
5. **X9.** Passes everywhere: the tested set of G1 and of G2 equals G0's in every assay and comparison.
6. **G-B 1 to 5 and 7.** G-B 1 (the first call equals a single-DA journey's table), G-B 2 (the reversed order gives each arm's table), G-B 3 (data set
   401: each guard arm equals a single-call journey's table), G-B 4 (the source state's hash is unchanged after each call) and G-B 5 (a call's warning
   classes name `omics_ruv_w_guard_features` exactly when it moved a feature; G0's never) pass in every condition; G-B 7 records the seconds of each
   call in every condition. **Design B is then confirmed; any failure of G-B 1 to 5 sends the counted run to design A.**
7. **Structural.** `P_columns` passes (the residual df and both inflation columns exist and are finite for every tested feature of an assay with
   k above 0); `P_g0_zero` passes (G0 moves no feature; its `w_off_df` and `w_off_vif` are 0 in every row).
8. **No failed journey.** No `G-B_journey` check row; a refusal at the factor or an earlier step would be a gate event (KIT-188's), listed and read, not
   an instrument failure.
9. **Blindness.** Every BLIND column of the rows is NA, including `s5w`; the counts `w_features`, `w_with`, `w_off_df`, `w_off_vif` and the hashes are
   written. No file named `extreme-*` is written.
10. **Row counts.** L12 432 rows and M12 648 rows (prediction 8 holding); grid rows 108 and 162.
11. **Seconds (G3).** Written per call. The mean seconds of one extra declared DA call at the masked conditions lie between 5 and 21 for L12 and between
    5 and 17 for M12 (the ticket's 5 s to 13 s expected and OR's time as the ceiling); a cell above 40 % over its estimate is re-split at the same R.
12. **Replay.** `replay-l1r.tsv` shows every compared column equal for both cells **if** KIT-188's L1 ran on the tree this request is bound to; that run
    was bound to 049c51b4 (its own `runs.tsv`), which is not this tree, so a difference is read, not predicted away. (The condition of 11.3, not verified.)
13. **Cost.** Each request's job is under its ceiling in `runs.tsv`.

## What is not predicted

Any estimand: S5w, the margins, the number or share of features moved at the masked conditions, k.

## Amendment 1 (2026-12-01): the fixed commit's one-unit check (implementation review IR1-01)

Written after the package fix commit 5e32ac781 and before any run of it or of the harness change; L1 above stays bound to cef8b60f and its predictions stand.
The fix: a comparison is estimable for the guard exactly when limma's contrast coefficient is finite, and its variance is the exact contrast step's
`stdev.unscaled^2` (Inf where the coefficient is finite and the variance is not). So the inflation columns can be `Inf`, and `NA` means the fit gives no
coefficient.

For the one-unit check on the fixed commit (L12 and M12, data set 401, all 18 conditions, same environment as L1; `K291_D_MIN=3`, `K291_C_MAX=2`):
1. `P_columns` is amended to: the residual df and the three inflation columns exist and are not missing for every feature with a finite p-value of an assay with k above 0
   (`Inf` allowed). It passes.
2. X1, X2, X2_k0, X5, X9, G-B 1 to 5 and 7 pass, as predicted above, in every condition.
3. G0 is unchanged by the fix: its tables equal the L1 run's G0 tables on the written columns (the fix changes only what a guard decides, and G0 decides nothing).
4. G-B 6 (k = 0 in every assay, three equal tables) and `P_g0_zero` pass.
5. The per-group observed counts (`obs_<group>`) are written in the diagnostics of a counted run, not in a lifecycle's.
6. Cost: each request under its ceiling in `runs.tsv`.

## Amendment 2 (2026-12-01): L1 send 1 (VAL-54 mechanics defect), the re-send, and the calibration units' structure

**L1 send 1** (`k291-l1-l12-cef8b60f`, `k291-l1-m12-cef8b60f`, runs 46506984752 and 46506989790): `sim-k291.R` stopped in 3 s at a parse error, `all(moved > 0 == flagged)` (a chained
comparison, `sim-k291.R:2001`); no journey ran and no result was produced or judged. The scorer's X8 self-test in the same request ran and passed 21 of 21 cases.
This is a mechanics defect with no result: fixed in its own commit (one parenthesis), and the item is re-sent once (send 2 of at most 3 per item, VAL-54). No expected value, edge, rule or comparison changes.

**Binding of the re-send.** The re-send is bound to the head that holds the implementation-review fixes (IR1-01, IR1-03 to IR1-06) in addition to that fix, because the fixed commit is the commit calibration will bind to
(the coordinator's ruling, conditions 1 and 2). Predictions 1 to 13 and Amendment 1 apply to it unchanged, with Amendment 1's `P_columns` and the following:
- Amendment 1 item 3 (G0 equals the L1 run's G0 tables) cannot be tested (no L1 run exists); it is replaced by G-B 1, which compares G0 with a no-guard journey on the same commit.
- Prediction 12 (replay against KIT-188's L1 rows) is as stated: read, not predicted.
- The diagnostics' per-group observed counts (`obs_<group>`) are written in a counted or calibration run, not in a lifecycle.

## Calibration units' structure (IR1-RC1-01), not judged for event counts

One `cal` unit per cell: data set 404, VD 20 %, all six scenarios, no lifecycle flag, `K188_JOBS=cal`; then `score-k291.R calibrate` on its `diag/`.
1. `diag/extreme-<cell>-404-404.tsv.gz` and `diag/grid-<cell>-404-404.tsv.gz` exist for L12 and for M12.
2. `calibration-grid.tsv` has 13 rows (4 for G1, 9 for G2); `share_moved` and `share_planted_moved` are finite in every row; `calibration-thresholds.tsv` exists with one row per guard.
3. The `obs_<group>` columns are present in the extreme files (L12 `obs_A`, `obs_B`; M12 `obs_A` to `obs_D`), and for every row with a recorded `n_obs`, `sum(obs_*) == n_obs`
   (the counts are taken over the samples the DA fitted).
4. The event counts of the grid are not judged.
5. Cost about 0.8 core-h with set-up.

## Amendment 3 (2026-12-01): L1 send 2 instrument defects of the replay, the calibrate step and the cal request (no result judged)

Written before any send of the fixed scripts. In `k291-l1b-m12-31b4a933` (run 46515996318) the sim runs (L1 M12 and the cal units) completed; three scripts stopped on mechanics, producing no judged result:
`replay-l1.R` (it selected columns KIT-188's L1 rows do not hold), `score-k291.R calibrate` (it bound the cells' diagnostics tables, whose observed-count columns differ), and the cal request itself (its sim ran data sets 401 to 403, not 404:
the request's reps were not set). Each is fixed in its own commit (the scripts; the cal request is a new request, `k291-cal2-*`, with data set 404). Predictions of Amendment 2 for the cal units stand, with the sim
run at data set 404 and `check-cal-structure.R` reading `diag/*-404-404.tsv.gz`. No expected value, edge, rule or comparison changes.

## Reads of L1 send 2 and cal2 (2026-12-01; the coordinator's rulings 1, 2 and 4; the audit's "L1 read")

- **Prediction 11: not met, cheap direction; no action.** L12's mean seconds per extra declared DA call were 4.6 (G1) and 4.65 (G2) against the predicted 5 to 21; M12's 5.4 and 5.5 are inside 5 to 17.
  G3 covers over-runs only; the correctness of each arm's table is shown by G-B 1 to 3, X1, X2, X5 and X9. Planning uses the measured seconds, sized on KIT-188's counted seconds (runs.tsv).
- **Prediction 12 (replay), the read.** The right target is KIT-188's L1r (package trees equal e4a6d4ae; 7ec04b43 for `l1r/l` data sets 402-403 and `l1r/m12` 401-403, 6838f5a9 for `l1r/cont` L12 401), not its first L1 (049c51b4, 176 package files apart),
  with which my local comparison compared (route drift, 18 and 6 crashed KIT-188 rows). The auditor's comparison of G0 (scoreset T) with L1r's GA rows (job deciding, T): L12 108 of 108 rows, M12 162 of 162, 95 shared columns, 0 differences
  (all statuses ok; k identical in every row). Input SHA-256 prefixes: L12 6f3c6134 against L1r's 76d212c4 and f07705c8; M12 8bdb4867. A reported read with stdlib only, no estimand computed; X6 in the first counted job stays the deciding replay.
- **`replay-l1.R` is retired** (deleted; `parse-check.R` no longer lists it). Neither calibration nor the counted run uses it.
- **Unblinded outputs at lifecycle data sets 401 to 403.** Script 3 of run 46515996318 ran the `cal` job without the lifecycle flag at 401-403 (a request defect, not 404) and wrote unblinded G0 rows and `extreme-*` per-feature
  tables for L12 and M12. They were not read for estimands by me, are not deciding data (1 to 400) nor calibration data (601 to 700), and changed no threshold, grid, edge or margin, all of which were fixed before them. To be repeated in `outcome.md`.
