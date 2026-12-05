# KIT-314 Part C: counted results (40 shards at package head 9c44a281; read 2026-12-06; no result re-run, no threshold changed)

Runs: 47511925627 to 47512008900 (kit314-c-s{1..4}-rNNNN, listed in runs.tsv). All 40 jobs succeeded, every script exited 0, no non-refusal error row, no duplicate key.
Integrity: S1, S3, S4 runs 1 to 1,000 and S2 runs 21 to 1,020 present in every run cell exactly (9 cells x 1,000 per simulator); seeds equal 100000 + 10000 x index + run in every row; the S2 shards start at run 21; meta files bind to commit 9c44a281, the five base-file hashes of the plan and K124_ARMS 1,2,7,17,51,52. BN and BA: `aliased` on 1,000 of 1,000 seeds in each of S1 to S4, no arm row. Cost 112.54 core-h (job minutes x 4 / 60); the simulator side totals about 142 of the 350 ceiling.
Merged outputs: tables in `counted/` (scored-means.tsv, decision-table.tsv, refusal-rates-merged.tsv, counted-shards.tsv, the merge script); the full merged row files (`s?-runs-merged.tsv`, declarations, errors) are in the run-tests worktree `k314-counted-merged/`.
Scoring: refused seeds are scored as arm 1 (VAL-590): 1,219 arm 52 rows and 6 arm 51 rows. Refusal rates: arm 52 in BM S1 1.000, S2 0.131, S3 0, S4 0.082; arms 51 and 52 in BP50 0.002 (2 seeds, the declaration has one batch level: "not applicable", counted; the same 2 seeds count for every arm in S1, S2 and S3, none in S4). Arm 7 refused nowhere.

## Reading against the frozen predictions (point estimates; results, not repaired)
- **P1 (B1 = S8).** Arm 51 equals arm 17 row by row: exact in S1, S3, S4 (1,000 of 1,000). **S2: not within 1e-12 on 81 of 1,000 rows** (largest differences FDP 0.015, power 0.03, 16 calls, bias 0.0008; the means 0.0759/0.4689 against 0.0759/0.4690). The prediction fails in S2; the lifecycle's five seeds did not show it. FDP "at the ceiling, about 0.05": arm 51 is 0.008 (S1), 0.076 (S2), 0.049 (S3), 0.290 (S4); the S4 declaration ceiling does not control FDP.
- **P2 (B0).** Arm 51 FDP 0.05 +/- 0.02 fails in all four scripts (0.008, 0.078, 0.000, 0.017), but it tracks arm 1 in the cell (0.007, 0.077, 0.000, 0.006), so the departure is the comparator's. Power change against arm 1: -0.026, -0.013, -0.002, +0.008 (predicted about -0.009): not P against arm 1 in any script.
- **P3 (BP25, BP50).** Fails. Arm 51 FDP is below 0.05 in S1 and S3 (0.015, 0.016; 0.015, 0.0002), rises with the mislabelled share only in S1, and falls in S2 (0.063 to 0.034), S3 and S4 (0.064 to 0.037). Power is not between arm 1 and arm 17 (S1 BP25 0.108 against arm 1 0.130). F is not read in BP50 against arm 1 in any script.
- **P4 (BU).** Arm 51 FDP above 0.07: S2 0.173 and S4 0.125 only (S1 0.025, S3 0.002). Arm 52 FDP within 0.02 of arm 7: S1, S2, S3 yes, S4 no (0.105 against 0.134). Arm 52 power against arm 7: -0.25 (S1), -0.31 (S2), -0.48 (S3), -0.11 (S4), far beyond the df cost of about 0.04. The median largest canonical correlation between W and the batch indicators is 0.97 to 1.00 in BU, BC and S8 in every script (above the predicted 0.3), 0.01 to 0.57 in BP25 and BP50.
- **P5 (BC, BM).** Estimable in all scripts (arm 51 runs on every seed). Arm 51 power in BC: 0.083, 0.197, 0.455, 0.246 (S1 to S4); in BM: 0.003, 0.394, 0.762, 0.416. FDP in BC 0.006, 0.066, 0.048, 0.338; in BM 0.003, 0.079, 0.060, 0.163; S4 is far from 0.05 +/- 0.02. Arm 1 itself is badly anti-conservative in BC (FDP 0.38, 0.58, 0.54, 0.52). Arm 52's k limit refuses in BM as predicted for "some seeds", on all seeds in S1.
- **P6.** Met: `aliased` 1,000 of 1,000 for BN and BA in every script, no arm row.
- **P7 (C3, C4).** Met for arms 51 and 52 on FDP: against arm 1 the largest difference in C3 is +0.002; power loss at most 0.007; C4 arm 51 FDP 0.004, 0.056, 0.000, 0.022 (arm 1: 0.004, 0.055, 0.000, 0.010), arm 52 0.051, 0.049, 0.073, 0.201 (arm 7: 0.051, 0.048, 0.078, 0.170).

## Decision table (script x option x cell; FDP margin 0.02, power margin 0.05, point estimate decides)
The ticket names "the comparator" as the script's default comparator, arm 7. Arm 51 has no factors, so against arm 7 it reads P wherever arm 7's factors add power; the rows against arm 1 are printed beside (`counted/decision-table.tsv`). Classes (holds / fragile / mixed), comparator arm 7 | arm 1:
| Script | Arm 51 (vs arm 7 / vs arm 1) | Arm 52 (vs arm 7 / vs arm 1) |
|---|---|---|
| S1 | mixed / mixed | mixed / fragile |
| S2 | fragile / fragile | mixed / mixed |
| S3 | mixed / mixed | mixed / fragile |
| S4 | mixed / fragile | mixed / fragile |
(Arm 51 cell by cell: see the file. Arm 51 reads F in BU in S2 on both comparators and in BM in S2, S3, S4. Arm 52 reads F in BM in S2, S3, S4 on both.)
The readings never authorise a default (VAL-598 stands). Decision-bearing items for the coordinator: which comparator the table uses for arm 51; P1 failing in S2 on 81 rows; the predictions P2 to P5 that fail as valid results.

## Rulings (VAL-632)
- The comparator for arm 51 stays arm 7, as frozen in the ticket; the arm 1 rows are printed beside it as description only.
- The S2 B1 mismatch (81 of 1,000 rows) is under a gold-standard results audit that reads code and data; no run is made for it until the coordinator sends a spec and budget.
- P2 to P5 stand as valid missed predictions, not repaired.
