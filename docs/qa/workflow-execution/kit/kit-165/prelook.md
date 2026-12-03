# KIT-165 disclosed pre-look (KIT-295 7.0 item 4; form of KIT-161 2.3)

**This record is committed before any run of the real-data RUV stage (KIT-295), and is pinned by SHA-256 in that stage's declaration.** It is written before any run: at the time of writing no stage job has executed and no stage number exists. After the run, what was seen is appended by reference to the stage's outcome; this file is not edited then.

Benchmark ticket: KIT-165, ticket revision 1.10, snapshot `ticket-snapshot.md` (SHA-256 `a4376578242e23dcd92805bfa2ac95586fc95ac7db9db6f1ca26db0081efae4a`), rules in `frozen-rules.md`.

## (a) What the stage computes on this ticket's data, and what it shares with the ticket's verdicts

The stage (KIT-295, KIT-299 3.1) runs every RUV option of the lipidomics route (legacy Automatic, legacy Manual, `groups_all_features`, `supplied_controls` with the `LBL_` standards, `first_pass_nulls`, `none`; `technical_replicates` not applicable) as its own journey, under the shipped normalisation (N1) and under internal standards alone (N2), on 45 sets of this ticket's data: the allocation units `lipid_s0` to `lipid_s3` (ten units per plate-association level s = 0, 1, 2, 3, that is phi = 0, 1/3, 2/3, 1; unit i of level s with the ticket's own seed `165000 + 1000 s + i`, i = 1 to 10; 12 extracts each, groups A and B) and the five balanced full-set splits `lipid_full` (seeds 165900 to 165904; 64 extracts). The unit counts are the stage's (ten per level), not the ticket's counted 250, 60, 60 and 30. It does not run the ticket's planted levels, its baseline arms (`baseline_deposited` and the others), the consensus checks (Bowden, Ghorasaini), the lifecycle units 921 and 922, the determinism twin or the replay.

On those option runs it computes (KIT-295 6.4, KIT-299 "Further measures"): the PCA separation and its companions with the plate partial R² (`s = 3`: aliased, not computable); per assay and contrast the false-call count and rate (calls over features tested; all 64 extracts are one material, so every call on an endogenous or unannotated feature is a false call), the bias and the root mean square error of the log2 fold change against 0; the p-value histogram, pi0, the Kolmogorov-Smirnov distance of the p-values to the uniform (per unit and as the mean empirical distribution function over the ten units of a level), the null rate at raw p < 0.05 and < 0.01; the relative log expression and local inverse Simpson index. It records the samples each option retains after the correlation filter, k and the controls.

**This includes quantities this ticket's verdicts judge.** The ticket's primary is the per-test null rate (raw p < 0.05, both assays pooled) of `ruv_legacy` and `ruv_calibrated` at s = 1 against 0.075 (P1), with the null rate at p < 0.01 (P1b), the any-call rate per assay and pooled (A1, E1b) and the null fold-change precision (L3). The stage's null rates at raw p < 0.05 and < 0.01, its false-call counts and its fold-change bias and root mean square error are computed from the same kind of tables, on the same data, and the stage's units 1 to 10 at s = 1 are the first ten of the ticket's 250 primary units (same seeds, same allocations). The stage's options `legacy Automatic`, `groups_all_features` and `none` under N1 are the ticket's `ruv_legacy`, `ruv_calibrated` and `ruv_off` (and `supplied_controls` with the `LBL_` standards is `ruv_standards`), but they run through the stage's own runner and not through this ticket's counted run, with ten units instead of 250, at the stage's default settings, and no baseline is run. The stage forms no interval against 0.075, no informativeness reading at s = 3, no "conservative" or "RUV not exercised" reading and no refused-units rule.

What was known of this data set before this record: the ticket records the facts F1 to F19 of its section 1.1 (file sizes and hashes, 64 extracts on two plates, 212 negative and 342 positive block rows, 209 of 212 negative rows named, the standards by name, published CVs, the KIT-124 simulated comparators); none is a null rate, a false-call count or a fold change on this data. In writing the preparation (`prepare.R`) the preparer also read, from the files named in (b), only their structure: the header line of each deposit table (column names), the sheet names, dimensions and header rows of Supplementary Data 7, the names in its repetition table (to check that each declared standard occurs once), and counts of rows and of cells that are empty or zero. These were recorded as structure (the area sheets of Supplementary Data 7 hold, below their repetition table, further tables with their own header rows; the repetition table has 213 rows for the negative and 342 rows for the positive mode; the sheet's columns are named by plate token and R number, not by well). No area was displayed, summarised or recorded (cells were parsed only to count empty and zero cells and rows), and no fold change, rate or p-value was computed.

## (b) Inputs, by SHA-256

The hashes are those of `data/benchmark/public/MANIFEST.tsv` (rows of ticket KIT-165, retrieved 2026-11-23) and of `inputs.tsv` beside this file; every runner job refuses a file whose SHA-256 differs. The stage reads the two deposit tables (`st2402_neg`, `st2402_pos`) and Supplementary Data 7 (`lerner_sd7`); the other rows of `inputs.tsv` are declared and hashed and are not read by the stage.

| Folder | File | Role | Bytes | SHA-256 |
|---|---|---|---|---|
| `lipidomics_ST002402` | `ST002402_AN003914_Results.txt` | `st2402_neg` | 1,363,677 | `247bbeab67c1ec99599204e90c8dd9249cff1a0d6bb4557cc7fea77e42217e12` |
| `lipidomics_ST002402` | `ST002402_AN003915_Results.txt` | `st2402_pos` | 1,689,096 | `e2c5cd574546d7e9eb67d922fc398aa67db72ad59b451d44ebb708e81ebf86aa` |
| `lipidomics_ST002402` | `41467_2023_36520_MOESM10_ESM.xlsx` | `lerner_sd7` | 439,199 | `9115e36ba409ebc6f61854d76ae70b1ba156bbd93108cda72ab0717253473045` |
| `lipidomics_ST002402` | `41467_2023_36520_MOESM9_ESM.xlsx` | `lerner_sd6` (declared, not read by the stage) | 361,623 | `c4718d4250d8221bc12518210b24e6fbfeb8f8d0911a6ee74cfc61460e6c1e5a` |
| `lipidomics_ST002402` | `41467_2023_36520_MOESM1_ESM.pdf` | `lerner_si` (declared, not read by the stage) | 2,244,937 | `f15f4653ceb8bd43dfbc293a7d2d39c5cf960be307931a914bc25c9d7b16c5e0` |

The deposit tables are CC BY-NC-ND 4.0 and not redistributable (`inputs.tsv`: `redistribution` `not_permitted`, `commit` `FALSE`): tables derived from them stay in the job; figures and summary numbers are the project's own results (VAL-47). The supplement files are CC BY 4.0. The ticket's `bowden_table` and `ghorasaini_si` rows are not in `inputs.tsv` (their hashes are recorded at the ticket's gate G-L3; `MANIFEST.tsv` lists Ghorasaini's table as not retrieved). The other files of the folder (the QTRAP table, the factors and summary JSON, the mwTab texts, the MTBLS1375 backup) are not inputs of the stage.

## (c) No verdict rule or margin of this ticket is applied

The stage applies none of this ticket's classes, bounds, margins or levels (0.075 per test and 0.015 at p < 0.01; 0.025 and the log(1.10) precision margin; the 97.5 % and 98.75 % bounds; N = 250 and its refusal tolerance), its informativeness rule, its guards, its readings (pass, fail, conservative, inconclusive, "RUV not exercised") or its decision rules, and forms no interval of the ticket's kind. It reports no verdict of the ticket and says that no method passes or fails (KIT-295 12 criterion 6; KIT-299 1). The ticket's verdicts are made only by this ticket's own counted run, on the rules frozen in `frozen-rules.md`.

## (d) Choices made after the look

Empty at commit. Any later change to a benchmark ticket's declared choice is added with its reason and whether the look could bear on it.

| Choice made after the look | Reason given a priori | Could the look favour it? | Handling |
|---|---|---|---|

## (e) Methods sentence

"Per-test false-positive rates, false-call counts and p-value calibration of each RUV option on same-material mock allocations (ten per plate-association level, and five balanced full-set splits) of the deposited ST002402 lipidomics data (64 extracts of one reference material on two plates, both polarities) were computed in a real-data stage that ran before the validation protocol for this data set was applied to its counted run; the choices made after that look are listed in the validation record, and no verdict rule or margin of the validation was applied to them."

This sentence has the form of KIT-161's (its 2.3 item 5). It adds no restriction of the claim the ticket may make: whether the look limits the class the ticket may claim (KIT-161 limits IonStar to non-inferiority) is not decided by this record.

## (f) Scoring code

The scoring code (RC1-06 (d)): VAL-11 says each ticket's scoring code is pinned by its declaration; the benchmark tickets' scoring code does not exist yet and will be written after this look. Each benchmark ticket's implementation audit must check its scoring code against the frozen text.

For KIT-165 that code is `score-k165.R` (with the post-cell hook `k165PostCell` and `k165Pca`), `plot-pca-k165.R`, `coverage-k165.R` and `pre-k165.R` (ticket 7.1), and `tests/testthat/test-k165-*.R` (ticket 10): none exists at this commit. `prepare.R`, `inputs.tsv` and `tests/test-prepare.R` beside this file are the stage's step-P preparation, pinned separately (KIT-295 7.0 item 3); they are not scoring code.
