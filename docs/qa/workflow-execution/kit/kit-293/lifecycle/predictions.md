# KIT-293 B0: the blind lifecycle, predictions and enumerated outputs (ticket r1.2, 9.3 and 9.4; VAL-11, VAL-150), committed before any request

Written 2026-12-01 before B0 was sent. The run is blind (`K188_LIFECYCLE=1`): every estimand column of the rows is written NA (`BLIND`), the rows'
SHA-256 is recorded, and no FDP, power or S1 value is read. The predictions are structural: they name checks and counts that do not depend on a blinded
estimand. A prediction not met is an unpredicted verdict: stop, hand back (VAL-54). The identities are structural facts of the harness; a failed
identity is a finding returned to the owner, not an instrument fault. Nothing was run to write this file (no R on the laptop; stdlib `python3 -I` only).

## What runs

- Package commit: the commit named in `runs.tsv` (staging 0a7391fb9 with KIT-188's harness commit f1cc201a merged, and `sim-k293.R`, `score-k293.R`,
  `parse-check.R`, this file).
- One request, three steps in order. (1) `parse-check.R` (timeout 5): parse of the three files, X7', and the scorer's self-test X6 as a child process.
  (2) `sim-k293.R L Ln6,Ln12,Ln64,Lsh5,Lsh40,Lsh40up,Lf100,Lf400,L64,Mn6,Mn20,M168s 401 402 k293-b0` with `K188_JOBS=e0,n0,q2,d7,vd`,
  `K188_LIFECYCLE=1`, `K188_JOB=b0`, `K188_WORKERS=4`, `OMP_NUM_THREADS=1`, no `K188_SMOKE`, no `K188_FAULT`. Data sets 401 and 402 (never scored).
- Units: 19 per data set, 38 in all: e0 on the 12 cells; n0 on L64, M168s, Ln6, Mn6; q2, d7 and vd on L64.
- Arms (ticket 5.2; every arm except A0, A0u and OR runs `filter = FALSE` and `ids = T`, the standards added where ITSD is on):

| Unit | Arms (journeys per data set) |
|---|---|
| e0 L64 | A0, Nn, I, X, OR (5) |
| e0 Ln6, Ln12, Ln64, Lsh5, Lsh40, Lsh40up, Lf100, Lf400 | A0, IT, Qn, Sc, Nn, OR, I, X (8 each) |
| e0 Mn6 (M0 and M1 merged) | A0, Qn, Sc, Nn, OR, A0s, IT, X (8) |
| e0 Mn20 | A0, Qn, Sc, Nn, OR, X (6) |
| e0 M168s (M0 and M1 merged) | A0, Nn, A0s, IT, X, OR (6) |
| n0 L64 / M168s / Ln6 / Mn6 | A0, Nn (2) / A0, Nn, IT (3) / A0, IT, Qn, Sc, Nn, OR (6) / A0, Qn, Sc, Nn, OR (5) |
| q2 L64 | A0, the nine variants, S0, I, A0v_ of each variant (21) |
| d7 L64 | A0u, then A0, IT, Qn, Sc at sigma 0.1 (suffix d10) and 0.25 (d25) (9) |
| vd L64 (E0 VD 20 %) | A0, IT (2) |

In a metabolomics unit that carries standards (Mn6, M168s) A0 is M0's A0 (ITSD off, `ids` = the rows without `IS_`), the M0 arms run on T, and A0s and IT run on
T and the five standards.

## Enumerated outputs (under the request's `out` directory `k293-b0`)

| File | Content |
|---|---|
| `rows/l-<cell>-401-402-l1.tsv.gz` | twelve files, one per cell, the rows (scoring set T), one per family; estimand columns NA |
| `checks-b0.tsv`, `checks-b0-start.tsv` | the checks below, plus KIT-188's route checks E3 (lipid and metab), E4 and E12_patterns, `E6` and `E15_silence` |
| `timing-b0.tsv`, `status-b0.tsv`, `provenance-b0.json`, `console.log` | seconds and errors per unit; statuses; provenance and the tables' SHA-256 |
| `k293-parse/x6.tsv`, `parse` console | the parse request's output |

## Predictions

1. **Parse step.** 3 of 3 files `ok`; X7' prints `TRUE` (block of 156 lines, D1 2, D3 10); the self-test prints `KIT-293 X6: 45 of 45 cases pass`; the parse step
   exits 0. (Writer's stdlib replica of X7' on the files: TRUE.)
2. **Completion.** 38 units complete, no `unit_completed` failure, the parent exits 0 (a failed E15, E15R, E15_silence, GUARD_planted or unit_completed would
   stop with status 2: none is expected).
3. **Journeys and rows.** 274 journeys (2 x 137), every status `ok`: L64 78 journeys (156 rows, 2 assays x 1 contrast), Ln6 28 (56), Ln12 16 (32), Ln64 16 (32),
   Lsh5, Lsh40, Lsh40up, Lf100, Lf400 16 each (32 each), Mn6 26 (78 rows, 1 assay x 3 contrasts), Mn20 12 (36), M168s 18 (54). `n_T` equals `n_tested` and `lost`
   is 0 in every row (mask none, and at E0 VD 20 % `lost` may be above 0: only the set form of X4 is judged there).
4. **X9.** One row per unit (38), all `pass`: `n_runs` is 12, 24, 128, 64 (Lsh5, Lsh40, Lsh40up, Lf100, Lf400, L64), 24 (Mn6), 80 (Mn20), 168 (M168s).
5. **ID-I (A0 with standards against cyclic loess without).** 18 rows (L64 and the eight new lipid cells at e0, 2 data sets), all `pass`: largest |dlogFC| at most 1e-6
   (expected at floating-point scale, about 1e-14) and identical calls. **ID-I_Q2:** 18 rows (nine variants x 2 data sets), all `pass` on the same tolerance.
6. **X8 (metabolomics, A0 with standards equals M0's A0 on T).** 4 rows (M168s and Mn6 at e0, 2 data sets), all `pass`; this shows that the metabolomics ITSD step
   accepted the five `IS_` standards. If it did not, M1 is reported infeasible (the ticket's 14), not repaired.
7. **ID-X.** 24 rows (the twelve e0 cells x 2 data sets), all `pass`: X equals OR to 1e-6 with identical calls.
8. **X3, X4 (set form), X5, DA_reached.** One row per journey (274 each), all `pass`: no sample removed by the correlation step; per family the tested set equals the
   reference arm's and the DA family equals T; every step as declared (ITSD absent in I, X, Nn and M0 arms, present in IT, Qn and Sc of lipidomics, A0s and the variants;
   the filter step only in A0 and A0u; the correlation step absent in Nn, X and OR); E12 and E13 show as `itsd_ok` and `norm_ok` TRUE in every row, no `instrument` status.
   No `T_same` row.
9. **D3 (`D3_identical`).** 4 rows (M168s at e0 and n0, 2 data sets), all `pass`: features, labelled controls, oracle, theta, shift, uniforms, groups and the random
   number state after `generate()` identical between M168s (five standards) and M168 (none).
10. **D7.** `D7_level` 2 rows pass (finite levels, z of the features mean 0 and SD 1), `D7_applied` 4 rows pass (2 data sets x 2 sigma, the distortion changed the values).
11. **D2 checks.** `SEED_C` passes (new cells c = 12 to 21 distinct and at least 12; M168s equals M168's c = 4) and `BLOCKS_DIVIDE_PER` passes (Mn6 3 divides 6, Mn20 4 divides 20,
    M168s 14 divides 42). `E6` passes at every unit (38 rows).
12. **Blindness.** Every BLIND column of the rows is NA; the rows' SHA-256 is written in `timing-b0.tsv`. The identity checks write the largest |dlogFC| between two arms
    (a structural value, as in KIT-292); no FDP, power or S1 is written or read.
13. **Seconds (recorded, not judged).** Per journey and per design, from the rows' `seconds`. Estimates (the ticket's time model, KIT-292 seconds; core-seconds for
    the 38 units): 13,100 in all; per data set L64 2,146 (all five jobs), Ln64 557, Ln6 459, Lf400 493, Lsh5/Lsh40/Lsh40up 392 each, Ln12 289, Lf100 249, M168s 632, Mn6 325,
    Mn20 227. A design more than 40 % above its estimate is re-split at the same R before the declaration.
14. **Cost.** The request is priced at 4.31 core-hours expected on KIT-292's seconds, 5.25 on KIT-188's basis, 6.63 at the ceiling (KIT-188 basis, x 1.30 outside the
    bases), against 4.8 in the ticket's r1.2 table: the ticket's B0 priced one unit per design, this B0 also runs the identity arms (I and X and OR at every design, the
    nine A0v arms of ID-I_Q2, S0). Timeout 150 (1.5 x the plan of 99 minutes at the ceiling), hard ceiling of the request (150 + 10) x 4 / 60 = 10.67.

## What is not predicted

Any estimand (FDP, power, null rate, slopes, `err_med`); the value of the largest |dlogFC| of an identity beyond "at most 1e-6"; the number of features kept by the filter
(only that it is the same across arms of a unit); the seconds beyond the estimates above.

## Amendments

(none yet; a mechanics fix is committed with this file amended first, VAL-54, at most three re-sends per item)

## Result of B0 (run 46567394563, request k293-b0-5e2ad27f, package commit 5e2ad27f4e8de77700e2449dad987f9224d6a64f; recorded 2026-12-01, before any counted job)

Every check against its prediction (records in `lifecycle/b0/`; nothing was re-run or amended):

| # | Prediction | Observed |
|---|---|---|
| 1 | parse 3 of 3 ok, X7' TRUE (156 lines, D1 2, D3 10), X6 45 of 45, exit 0 | as predicted: 3 of 3 `ok`; X7' TRUE (D1 2, D3 10, block 156 lines); `KIT-293 X6: 45 of 45 cases pass`; exit 0 (scripts.tsv: parse 0 s ok) |
| 2 | 38 units, 0 errors, exit 0 | as predicted: 38 units, 0 with an error, wall 30.8 min (1,848 s), exit 0 |
| 3 | 274 journeys, 604 rows by cell, all `ok`; `lost` 0 at mask none | as predicted: 274 journeys; rows L64 156, Ln6 56, Mn6 78, M168s 54, Mn20 36, Ln12/Ln64/Lsh5/Lsh40/Lsh40up/Lf100/Lf400 32 each (604); all `ok`; `lost` > 0 only in 6 of the 8 `vd` rows (E0 VD 20 %, allowed by the prediction) |
| 4 | X9 38 rows pass | as predicted: 38 pass (n_runs equals groups x per at every design) |
| 5 | ID-I 18 rows pass; ID-I_Q2 18 rows pass | **count differs, verdict as predicted:** ID-I has 20 rows, all pass (largest |dlogFC| 3.9e-14); the 2 extra are the q2 unit's own A0 against I (the q2 arm list holds both), which the count of 18 left out. ID-I_Q2: 18 pass (largest about 3.6e-14) |
| 6 | X8 4 rows pass | as predicted: 4 pass (M168s 8.9e-15 and 7.1e-15, Mn6 4.4e-15 and 5.3e-15): the metabolomics ITSD step accepted the five `IS_` standards, M1 is feasible |
| 7 | ID-X 24 rows pass | as predicted: 24 pass |
| 8 | X3, X4, X5, DA_reached 274 each pass; no T_same | as predicted: 274 each, all pass; no `T_same` row; `E15_silence` passes (no instrument row, no itsd_ok or norm_ok FALSE) |
| 9 | D3_identical 4 pass | as predicted: 4 pass |
| 10 | D7_level 2, D7_applied 4 pass | as predicted |
| 11 | SEED_C, BLOCKS_DIVIDE_PER pass; E6 38 pass | as predicted: pass; E6 38 pass; E3 (lipid, metab), E4, E4b, E12_patterns 9 pass |
| 12 | blindness | as predicted: every BLIND column NA in the 604 rows; the rows' SHA-256 in `timing-b0.tsv` |
| 13 | seconds recorded | recorded in `journey-seconds.tsv`; **far below the model**: unit seconds 7,211 against the estimated 13,100 (0.55), journey seconds 6,982; L64 A0 34.7 s (model 59.6), M168s A0 43.5 s (model 75.1), Ln64 A0 59.7 s; runner AMD EPYC 9V45, 4 cores |
| 14 | cost 4.31 expected, 5.25 KIT-188 basis, 6.63 ceiling | measured: scripts job 38.5 min, plan 0.4, results 0.5: 39.4 minutes = 2.63 core-hours, below the expected |

## Post-B0 structural changes (2026-12-01, the coordinator's rulings on the auditor's B0 read; no estimand, edge or rule moves)

1. ID-I count: the 20-against-18 is a prediction-count error (the q2 unit holds A0 and I, so the generic ID-I also fires there); recorded, not a verdict.
2. ID-I and ID-I_Q2 run on 1 data set per L design and per variant in the counted jobs (`K293_IDI_SETS` 1); S0 stays on data sets 1 to 5 (`K293_S0_SETS`).
3. Q2 class "advantage not shown" (IT neither resolvably ahead nor resolvably worse than cyclic loess): reported, never robust, toward the degradation point and not the break point; X6 now has 47 cases.
4. Tie display order CL, Qn, Sc, IT, Nn (M0: CL, Qn, Sc, Nn): `R/utils_omic_gui_config.R:1306-1307`, `R/mod_omic_norm_panels.R:49`.
5. Reader check (`score-k293.R reader`) and the request-level X1 (`score-k293.R x1`), run as scripts of the first counted request.
