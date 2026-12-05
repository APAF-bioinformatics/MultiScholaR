# KIT-314 Part C: counted results (40 shards at package head 9c44a281; read 2026-12-05; no result re-run, no threshold changed)

Runs: 47511925627 to 47512008900 (kit314-c-s{1..4}-rNNNN, listed in runs.tsv). All 40 jobs succeeded, every script exited 0, no non-refusal error row, no duplicate key.
Integrity: S1, S3, S4 runs 1 to 1,000 and S2 runs 21 to 1,020 present in every run cell exactly (9 cells x 1,000 per simulator); seeds equal 100000 + 10000 x index + run in every row; the S2 shards start at run 21; meta files bind to commit 9c44a281, the five base-file hashes of the plan and K124_ARMS 1,2,7,17,51,52. BN and BA: `aliased` on 1,000 of 1,000 seeds in each of S1 to S4, no arm row. Cost 112.54 core-h (job minutes x 4 / 60); the simulator side totals about 142 of the 350 ceiling.
Merged outputs: tables in `counted/` (scored-means.tsv, decision-table.tsv, refusal-rates-merged.tsv, counted-shards.tsv, the merge script); the full merged row files (`s?-runs-merged.tsv`, declarations, errors) are in the run-tests worktree `k314-counted-merged/`.
Scoring: refused seeds are scored as arm 1 (VAL-590): 1,219 arm 52 rows and 6 arm 51 rows. Refusal rates: arm 52 in BM S1 1.000, S2 0.131, S3 0, S4 0.082; arms 51 and 52 in BP50 0.002 (2 seeds, the declaration has one batch level: "not applicable", counted; the same 2 seeds count for every arm in S1, S2 and S3, none in S4). Arm 7 refused nowhere.

## Reading against the frozen predictions (point estimates; results, not repaired)
- **P1 (B1 = S8), corrected by VAL-634 (audit R-02, R-03, R-04).** Arm 51 equals arm 17 exactly in S1, S3, S4 (1,000 of 1,000; by construction, not independent evidence). **S2: 249 of 1,000 rows differ on a finite measure at 1e-12 (288 when a measure missing for arm 51 only is counted)**; the first count of 81 rows covered FDP, power and calls only. The same holds in the other S2 cells with the true labels declared: BU 299, BC 998, BM 247 rows. The cell means agree within 0.003 (B1 FDP 0.0759 both; power 0.4689 and 0.4690). The cause is the package's rule at 9c44a281, not the instrument: on the limpa route `ruvBatchInestimableFeatures` removes proteins whose observed samples cannot separate group from batch before the test, and the harness's arm 17 does not apply it; every differing row carries the missing-measure marker, every identical row none. The FDP clause (about 0.05) holds only in S3: arm 51 is 0.008 (S1, conservative), 0.076 (S2), 0.049 (S3), 0.290 (S4).
- **P2 (B0).** Arm 51 FDP 0.05 +/- 0.02 fails in all four scripts (0.008, 0.078, 0.000, 0.017), but it tracks arm 1 in the cell (0.007, 0.077, 0.000, 0.006), so the departure is the comparator's. Power change against arm 1: -0.026, -0.013, -0.002, +0.008 (predicted about -0.009): not P against arm 1 in any script. (VAL-634, R-05: against arm 7 arm 51 reads P in B0 in all four scripts; that is the absence of the removal step, not a cost of over-declaring. Like-for-like, arm 51 minus arm 1 in B0 power: -0.026, -0.013, -0.002, +0.008; arm 52 minus arm 7: -0.010, -0.005, -0.004, -0.009; in C3: arm 51 -0.007, -0.003, -0.004, -0.001, arm 52 -0.008, -0.003, -0.004, -0.001. Over-declaring a balanced batch costs at most 0.026 power and moves FDP by at most 0.011. In S4 the B0 decoy follows run order (median canonical correlation with the factors 0.87 against 0.21 to 0.23 in S1 to S3), which explains arm 51's small gain there, audit R-09.)
- **P3 (BP25, BP50).** Fails. Arm 51 FDP is below 0.05 in S1 and S3 (0.015, 0.016; 0.015, 0.0002), rises with the mislabelled share only in S1, and falls in S2 (0.063 to 0.034), S3 and S4 (0.064 to 0.037). Power is not between arm 1 and arm 17 (S1 BP25 0.108 against arm 1 0.130). F is not read in BP50 against arm 1 in any script.
- **P4 (BU).** Arm 51 FDP above 0.07: S2 0.173 and S4 0.125 only (S1 0.025, S3 0.002). Arm 52 FDP within 0.02 of arm 7: S1, S2, S3 yes, S4 no (0.105 against 0.134). Arm 52 power against arm 7: -0.25 (S1), -0.31 (S2), -0.48 (S3), -0.11 (S4), far beyond the df cost of about 0.04. The median largest canonical correlation between W and the batch indicators is 0.95 to 1.00 (S4 0.949 in BC, 0.964 in S8) in BU, BC and S8 in every script (above the predicted 0.3), 0.00 to 0.57 in BP25 and BP50.
- **P5 (BC, BM).** Estimable in all scripts (arm 51 runs on every seed). Arm 51 power in BC: 0.083, 0.197, 0.455, 0.246 (S1 to S4); in BM: 0.003, 0.394, 0.762, 0.416. FDP in BC 0.006, 0.066, 0.048, 0.338; in BM 0.003, 0.079, 0.060, 0.163; S4 is far from 0.05 +/- 0.02. Arm 1 itself is badly anti-conservative in BC (FDP 0.38, 0.58, 0.54, 0.52). Arm 52's k limit refuses in BM as predicted for "some seeds", on all seeds in S1.
- **P6.** Met: `aliased` 1,000 of 1,000 for BN and BA in every script, no arm row. Its weight is two fixed layouts (one per cell), not 8,000 independent trials (audit R-10).
- **P7 (C3, C4), corrected by VAL-634 (audit R-01, R-07).** Frozen comparator: arm 1. Arm 51 is met (within 0.012 everywhere). Arm 52 is met in C3 (largest FDP difference from arm 1 +0.004, S4: 0.0586 against 0.0545; power loss at most 0.009 in S1 and S3, arm 51's at most 0.007) and **missed in C4 in S1, S3 and S4**: share of runs with any call, arm 52 minus arm 1 = +0.047 (S1), -0.006 (S2), +0.073 (S3), +0.191 (S4), paired standard errors 0.007, 0.010, 0.008, 0.013. Against arm 7 the differences are 0.000, +0.001, -0.005 and +0.031 (SE 0.009): the excess is the removal step's, except S4's further 0.031. No class moves (C3 and C4 are not in the class rule). The earlier line compared arm 52 with arm 7 and called P7 met.

## Decision table (script x option x cell; FDP margin 0.02, power margin 0.05, point estimate decides)
The ticket names "the comparator" as the script's default comparator, arm 7. Arm 51 has no factors, so against arm 7 it reads P wherever arm 7's factors add power; the rows against arm 1 are printed beside (`counted/decision-table.tsv`). Classes (holds / fragile / mixed), comparator arm 7 | arm 1:
| Script | Arm 51 (vs arm 7 / vs arm 1) | Arm 52 (vs arm 7 / vs arm 1) |
|---|---|---|
| S1 | mixed / mixed | mixed / fragile |
| S2 | fragile / fragile | mixed / mixed |
| S3 | mixed / mixed | mixed / fragile |
| S4 | mixed / fragile | mixed / fragile |
(Arm 51 cell by cell: see the file. Arm 51 reads F in BU in S2 on both comparators and in BM in S2, S3, S4. Arm 52 reads F in BM in S2, S3, S4 on both.)
The readings never authorise a default (VAL-598 stands). Decision-bearing items for the coordinator: which comparator the table uses for arm 51; P1 failing in S2 (249 of 1,000 rows at 1e-12; see the correction above); the predictions P2 to P5 that fail as valid results.

## Rulings (VAL-632)
- The comparator for arm 51 stays arm 7, as frozen in the ticket; the arm 1 rows are printed beside it as description only.
- The S2 B1 mismatch was audited by reading code and data (audit R-04, VAL-634): see the P1 line above; the optional confirming run D-1 is below.
- P2 to P5 stand as valid missed predictions, not repaired.

## Corrections of VAL-634 (gold-standard results audit, 2026-12-05; tickets/kit/audits/AUDIT-KIT-314-results-20261205.md)
Integrity of all 40 runs is confirmed; every committed table is reproduced; the 16 decision classes are confirmed; no option reads "holds" in any script and VAL-598 stands. No number in any table changes. The corrections are the P1, P2, P7 and P4 lines above (R-01 to R-03, R-05, R-07), and these:
- **R-06, bounds.** Paired standard errors over the 1,000 runs of a cell are at most 0.011 for the FDP difference and the power difference in every decision cell. Cells within two standard errors of a margin (the letter could move only on the descriptive arm 1 comparator, none on the frozen arm 7 classes):
| Script, option, comparator, cell | FDP difference (SE) | Power difference (SE) | Letter | Could the class change |
|---|---|---|---|---|
| S1, arm 52 vs 7, BP25 | -0.0006 (0.0006) | -0.0527 (0.0022) | P | No (BP50 is P) |
| S2, arm 51 vs 7, BP25 | +0.0109 (0.0050) | -0.6696 (0.0069) | P | No (BU is F) |
| S2, arm 52 vs 7, BP50 | +0.0011 (0.0005) | -0.0492 (0.0029) | H | No (BU is P, BM is F) |
| S3, arm 52 vs 7, BC | +0.0118 (0.0071) | -0.4869 (0.0010) | P | No |
| S2, arm 52 vs 1, BP50 | +0.0176 (0.0035) | +0.6068 (0.0068) | H | Descriptive comparator only: mixed would become fragile |
| S3, arm 51 vs 1, BC | -0.4964 (0.0008) | -0.0519 (0.0013) | P | No |
| S4, arm 51 vs 1, BP25 | +0.0225 (0.0048) | +0.0031 (0.0019) | F | No (BU is F) |
- **R-08.** The letters F, P, H compare an option with a comparator, never with the nominal level; read them beside the absolute figures.
- **R-11.** The frozen row "any estimable cell where arm 51 beats the comparator and arm 17 is not reached": none exists against arm 7 (arm 51 beats arm 7 only in BM in S2, S3, S4, where arm 51 is arm 17). `decision-table.tsv` prints H for B0 where the frozen text says "P or not P only".
- **R-12 (outside this ticket).** The lipid/metab default (arm 7, package route) does not control FDP in the S4 batch cells (arm 7 FDP 0.185 B1, 0.189 BP25, 0.134 BU, 0.349 BC; global null any-call share 0.170); passed to the owner of the pre-selection question, untouched here.
- Where the S2 untested-protein count matters: arms 51 and 52 in S2 leave some proteins untested in every cell and the harness does not record the number; in any later run it should.

## D-1 result (run 47520757691, 2026-12-05)
The confirming run met every expectation of `predictions-d1.md`: arms 1, 17 and 51 reproduce the counted rows exactly; the diagnostic arm (arm 17 with the proteins the package rule would not test removed) equals arm 51 on all 20 runs; the untested count is 1 on runs 21, 23, 38, 40 and 0 elsewhere. The package's removal rule is the whole cause of the S2 B1 mismatch in these runs. Diagnostic only; no counted cell changes.
