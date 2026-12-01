# KIT-292 B0: the blind lifecycle, predictions and enumerated outputs (ticket 11.3; VAL-11, VAL-150), committed before any request

Written 2026-12-01 before B0 was sent. The run is blind (`K188_LIFECYCLE=1`): every estimand column of the rows is written NA (`BLIND`), the
rows' SHA-256 is recorded, and the logFC, t and p columns of the per-feature mechanism table are written NA (its schema and its other columns
are checked). The predictions are structural: they name checks and counts that do not depend on a blinded estimand. A prediction not met is an
unpredicted verdict: stop, hand back (VAL-54). The identities are structural facts of the harness (ticket 2.3, 6.2); a failed identity is a
finding returned to the owner, not an instrument fault.

Ruling of the coordinator (2026-12-01): B3's arms (quantile, scale, ITSD alone at L64, median centring at M168) are covered by B0 on data sets
401 to 403 with structure-only predictions, priced and recorded, inside the accepted 42.8 core-hour ceiling (never above 53.5 with the reserve).

## What runs

- Package commit: the bound commit named in `runs.tsv` (staging 92334cab with KIT-188's harness commit f1cc201a merged, and `sim-k292.R`,
  `score-k292.R`, `parse-check.R`).
- One request: `sim-k292.R L L64,M168 401 403`, `K188_JOBS=b0`, `K188_LIFECYCLE=1`, `K188_WORKERS=4`, `OMP_NUM_THREADS=1`, no `K188_SMOKE`,
  no `K188_FAULT`. Six units (data sets 401, 402, 403 of each cell), each unit running every B0 condition and arm. A parse check (`parse-check.R`,
  including X7) and the scorer's own X6 (`score-k292.R selftest`) are sent before B0 and have their own predictions at the end of this file.
- Conditions (generator seeds as KIT-188's, `188000000 + 100000 c + 10000 s + r`): **E0 none, E0 VD 20 %, N0 none**.
- Arms (ticket 5.2, 6.5; every arm except A0 and OR runs `filter = FALSE` and `ids = T`, the standards added where ITSD is on):
  - **L64**: A0, A0f, A0c, I, X, OR in all three conditions; B3's Qn (quantile), Sc (scale) and IT (ITSD alone, method none) in the two conditions
    at mask none (E0 none and N0 none). ITSD stays on in Qn and Sc (the route with the between-sample method replaced); the correlation step stays
    on in A0, A0f, I, Qn, Sc and IT and is off in A0c and X.
  - **M168** (no ITSD): A0, A0f, A0c, X, OR in all three conditions; B3's Qn, Sc and MC (median centring: the input less each sample's median
    over T's features of the assay, method none, correlation step on) at E0 none and N0 none.

## Enumerated outputs (under the request's `out` directory)

| File | Content |
|---|---|
| `rows/l-L64-401-403-l1.tsv.gz`, `rows/l-M168-401-403-l1.tsv.gz` | the rows, scoring set T, one per family; L64 144 rows (3 data sets x 24 journeys x 2 assays), M168 189 rows (3 x 21 journeys x 3 contrasts); estimand columns NA |
| `rows/mech-<cell>-b0-<r>-all-all.tsv.gz` | six files, the per-feature table of arms A0, I (L64), X and OR in each of the three conditions; logFC, t, p NA; theta, mean_log2 and sigma2_true written |
| `checks-<job>.tsv`, `checks-<job>-start.tsv` | the checks listed below, plus KIT-188's route checks E3, E4, E6 and E12_patterns and `E15_silence` |
| `timing-<job>.tsv`, `status-<job>.tsv`, `provenance-<job>.json` | per unit seconds and error; statuses; the run's provenance and the tables' SHA-256 |
| `console.txt` | the console |

## Predictions

1. **Completion.** Six units complete, no `unit_completed` failure, the parent exits 0 (`K188_SMOKE` unset, so a failed prediction of E15, E15R,
   E15_silence, GUARD_planted or unit_completed would stop with status 2: none is expected).
2. **Row counts.** L64 144 rows and M168 189 rows if no journey fails; every row has status `ok`; `n_T` equals `n_tested` in every row and `lost` is 0.
3. **Journeys per cell.** L64 72 journeys (3 data sets x [E0 none 9, E0 VD 20 % 6, N0 none 9]); M168 63 journeys (3 x [8, 5, 8]). Arm Qn, Sc and IT
   (L64) and Qn, Sc and MC (M168) appear only in the conditions at mask none; I appears only at L64.
4. **ID-F and ID-C pass in every condition.** A0 equals A0f and A0 equals A0c, byte for byte on assay, comparison, feature, logFC, t, p, q and bh:
   9 rows each at L64 and 9 at M168, all `pass`.
5. **ID-I at L64.** At mask none (E0 none and N0 none, 6 rows) A0 equals I with the largest absolute difference of logFC at most 1e-6 and
   identical calls (q < 0.05): all 6 `pass`; the written value is expected at floating-point scale (not predicted more finely; below 1e-6 is the
   prediction). At E0 VD 20 % (3 rows) the check reports only that both arms reach the DA: 3 `pass`; the difference it writes is B2's estimand and
   is not predicted. M168 has no ID-I row.
6. **ID-X in every condition of both cells.** X equals OR to the tolerance (largest absolute difference of logFC at most 1e-6, identical calls):
   9 rows at L64 and 9 at M168, all `pass`, at E0 none, E0 VD 20 % and N0 none (the sample shift is the only difference between the route's input and
   the oracle's in all three; the written value is expected at floating-point scale).
7. **X3.** One row per journey (L64 72, M168 63), all `pass`: no sample removed and no one-assay removal in any arm.
8. **X4.** One row per journey, all `pass`: `lost` is 0 and the DA family of the arm equals T in every assay.
9. **X5.** One row per journey, all `pass` (KIT-188's E1 with the arm's flags): ITSD absent in I and X (and in every M168 arm); the filter step absent in
   every arm except A0; the correlation step absent in A0c and X; the between-sample step present in every arm (its method is set by the journey's argument and read
   from the data by E13, not from the provenance). KIT-188's E12 (ITSD acted, L64 arms with ITSD) and E13 (the between-sample method acted, Qn and Sc and the
   loess arms) show as `itsd_ok` and `norm_ok` TRUE in every row; no row has status `instrument` (`E15_silence` passes).
10. **DA_reached.** One row per journey, all `pass`.
11. **`T_same`.** No `T_same` row (every arm keeps A0's set minus the standards).
12. **Mechanism tables.** Six files; per (data set, condition) the four arms (three at M168: A0, X, OR) have the same number of rows, equal to the
    sum of `n_T` over the A0 rows of the condition; `logFC`, `t` and `p` are NA in every row; `theta`, `mean_log2` and `sigma2_true` are written and
    finite; `S2_helper` passes in all 9 conditions of each cell (the helper's feature variances have median 0.25 by construction).
13. **X7 (static).** `generate()` in `sim-k292.R` equals `sim-k188.R` lines 192 to 337 byte for byte (the parse check; checked locally by the
    writer with a stdlib comparison before the request: equal).
14. **Blindness.** Every BLIND column of the rows is NA; the rows' SHA-256 is written in `timing-<job>.tsv`; no estimand is read by the writer.
15. **Seconds (recorded, not judged).** Per arm and cell the journey seconds are recorded. The estimates (KIT-188 means over the three masks, ticket
    10; the arms outside KIT-188 priced as NO or, without loess, as X): L64 A0 and every loess arm 75, X 61, OR 47, Qn and Sc 75 (priced as NO), IT 61;
    M168 A0 and every loess arm 96, X 87, OR 79, Qn and Sc 96, MC 87. A cell more than 40 % above its estimate is re-split at the same R before B1.
16. **Cost.** The request's job is under its ceiling in `runs.tsv`; B0 is priced at 4.31 core-hours expected and 4.83 at the ceiling (ticket 10:
    3.49 and 3.89, plus 0.82 and 0.94 for the 36 B3 journeys), hard ceiling of the request 6.00 (timeout 80 minutes + 10, x 4 / 60).

## What is not predicted

Any estimand (FDP, power, null rate, slopes, `err_med`); the value of the largest difference of logFC at E0 VD 20 % for ID-I; the number of
features kept by the filter (only that it is the same across arms); the seconds beyond the estimates above.

## The parse request (sent before B0)

`parse-check.R` and `score-k292.R selftest <dir>` on the package commit. Predictions: every file parses (3 of 3 `ok`); X7 prints `TRUE`; the
self-test prints `KIT-292 X6: 16 of 16 cases pass` and writes `x6.tsv` with 16 rows all `pass`; both scripts exit 0. A failure with no judged
result is a mechanics defect (VAL-54: fixed in its own commit with this file amended first, at most three re-sends).

## Amendment 1 (2026-12-01, after B0 run 46515595266): X4's wording (VAL-54: a check-wording defect, no result judged, nothing re-sent)

B0 showed that predictions 2 and 8, and the ticket's X4 clause "`lost` = 0", are false wherever the mask leaves a T feature untestable: at E0 VD 20 %
`lost` is 1 to 3 summed over the families of a data set in every arm (A0, A0f, A0c, I, X, OR), the DA family still equals T, and KIT-188's own NO and
OR rows have `lost` > 0 in 328 of 800 families at L64 and 766 of 1,200 at M168 (0 at mask none). B0's 33 FALSE X4 rows (all at E0 VD 20 %) are recorded
as this wording defect, decided before the declaration (Implementation review 1, IR1-01; coordinator's ruling).

X4 is now the set form, in force for B1, B2 and B3 (and as the reading of B0's rows): **for each (assay, contrast) family, the set of T features with
a finite p equals A0's, and the analysed feature set (the DA family) equals T.** In B2, where OR comes from KIT-188's rows, the scorer checks OR's
per-family `lost` against A0's. At mask none `lost` is still 0 in every family (predicted for B1, which runs at mask none: 0 failing X4 rows). The
change is check-only (`runConditionK292` and the scorer); `generate()` is untouched (X7 holds). The B0 rows are not re-run and not re-judged under
the new form (its p columns are blinded, so the sets cannot be read there; the per-family counts were equal across arms in all 15 VD 20 % families).

Blindness (IR1-02): at E0 VD 20 % B0's ID-I row also wrote the largest |dlogFC| (0.0197, 0.0232, 0.0207) and "same calls" (FALSE for data set 401),
beyond the enumerated "both arms reach the DA" of ticket 11.3. The written figures were not an estimand of any decision (B2's contrast, level and
classes were fixed in r1.3 before B0; data sets 401 to 403 are never scored). Disclosed; no re-run.

X3 (IR1-03): for B3's arms (Qn, Sc, IT, MC) X3 is reported, not a stop: a sample removed by the correlation filter under an alternative normalisation
is part of that alternative's behaviour. For every other arm X3 remains a stop.

## Predictions for B1 (jobs b13, E0 none, data sets 1 to 20, both cells; sent after the declaration)

One request: the parse check (`parse-check.R`) first, then `sim-k292.R L L64,M168 1 20` with `K188_JOBS=b13`, not a lifecycle run. Journeys: L64 140
(20 x A0, I, X, OR, Qn, Sc, IT), M168 120 (20 x A0, X, OR, Qn, Sc, MC); rows L64 280, M168 360 (2 assays; 3 contrasts). Predictions: parse 3 of 3 ok and
X7 TRUE; 40 units, 0 errors; ID-F and ID-C not run; **ID-I (L64, 20 rows), ID-X (40 rows) all pass** with largest |dlogFC| below 1e-6; **X4 in the set
form passes in every journey** (mask none: `lost` 0); X3 passes in every journey (B3's arms reported); X5 and DA_reached pass; no `T_same`; the mechanism
tables are written for A0, I (L64), X and OR with logFC, t and p; X1 (the replay of A0 against KIT-188's NO rows and OR against its OR rows, data sets
1 to 20, E0 none) passes in both cells, scored later by `score-k292.R`.
