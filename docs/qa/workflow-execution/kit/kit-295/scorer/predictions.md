# KIT-295 scorer: predictions, committed before the code and before any run (VAL-54, VAL-11)

Scope: the scorer of KIT-295 sections 6, 6.4 and 9 (audit AUDIT-KIT-295-299-plan-20261201, D-01), proved on synthetic
inputs with hand-computed answers, plus a "schema-check" mode. No R on the laptop: the first execution of every
line is on a GitHub runner through run-tests. Nothing here reads `data/benchmark/` or any real number.

## What each known-answer test expects (hand computed; recorded here before the code)

PCA separation (`scPcaSeparation`), 50 features, one informative:
- 4 samples, feature 1 = 0, 2, 10, 12, groups A A B B, the 49 others constant: D_w = sqrt(2) = 1.414214, D_b = 10,
  S = 7.071068; with k = 1: D_w,df = sqrt(4 / (4 - 2 - 1)) = 2, D_b,full = 10, S_df = 5.
- 6 samples, feature 1 = 0, 2, 10, 12, 20, 22, groups A A B B C C: D_w = sqrt(2), D_b primary (A, B) = 10,
  D_b mean over the three pairs = (10 + 20 + 10) / 3 = 13.333333.
- 49 common features (one feature has an NA in one sample): "not computed: too few common features (49)".
- one group: "not computed: one group"; a group of one sample: "not computed: a group has one sample".
- n - G - k < 1: S_df "not computable"; the m-PC values stay computed.

Truth accuracy (`scTruthAccuracy`), a toy table of 10 truth rows (5 positives with theta +1 or -1, 5 nulls):
- 6 calls: 3 true (right sign on positives), 1 wrong-sign call on a positive, 2 calls on nulls: FDP = 3/6 = 0.5.
- one positive untested by the option but tested by the baseline `none`: TPR = 3 / 5 = 0.6 (denominator = positives
  the baseline tested; the untested one counts as not called); a positive untested by the baseline too: denominator 4.
- a row with NA p is untested: it is not a call, not in the scored set, not in the bias or RMSE.
- bias and RMSE over positives and over nulls separately, from errors fixed by hand (positives e = +0.5, -0.5, 1, 0, 0:
  bias 0.2, RMSE sqrt(1.5/5) = 0.547723; nulls e = 0.1, -0.1, 0, 0, 0: bias 0, RMSE sqrt(0.02/5) = 0.063246).
- no calls: FDP = 0 with n_calls = 0.

Other measures:
- LISI: inverse Simpson of (0.5, 0.5) = 2, of (0.9, 0.1) = 1.219512, of (1) = 1; Gaussian weights found by bisection
  have perplexity P within 1e-3; two labels far apart in the score space give a median LISI of 1 (within 1e-6);
  alternating labels on a line of 12 points give a median between 1.6 and 2; n < 12: "not computed: too few samples".
- `qvalue::pi0est` called with its defaults on a constructed p-vector of 1,000 uniform quantiles ((i - 0.5) / 1000):
  pi0 equal to the direct call with defaults (the scorer adds nothing), and at most 1; fewer than 100 p: "not computed".
- KS distance of p = (i - 0.5) / 10, i = 1..10, to the uniform: D = 0.05; of ten p all 0.5: D = 0.5; the mean-ECDF D of
  two units whose ECDFs average to the uniform grid; null rates at p < 0.05 and p < 0.01 by direct count.
- leave-one-out RLE: a group of 3 samples with values 1, 2, 6 for one feature: the reference of the sample with 1 is
  median(2, 6) = 4, so its deviation is -3; of the sample with 2 is median(1, 6) = 3.5, deviation -1.5; of the sample
  with 6 is median(1, 2) = 1.5, deviation 4.5 (no deviation is exactly 0).
- Lin's concordance: x = (1, 2, 3), y = x: 1; y = x + 1: 4/7 = 0.571429 (variances with divisor n); Pearson of y = x + 1
  is 1; a sign-flipped y = -x: -1.
- partial R^2: the 8-sample orthogonal design (group A A A A B B B B, batch 1 1 2 2 1 1 2 2, y = 3 g + 2 b + e, e = +1 -1 +1
  -1 +1 -1 +1 -1): nuisance partial R^2 = 0.5; group R^2 without the nuisance = 18/34 = 0.529412; with a W equal to the
  batch indicator the nuisance partial R^2 is 0 (to 1e-10); residual df below 2: "not computable: no residual degrees
  of freedom" with the df reported.
- chance level qbeta(0.5, q/2, nu/2): (1, 11) = 0.041 (+- 0.002), (1, 61) = 0.0075 (+- 0.0005), (4, 41) = 0.076
  (+- 0.002), (20, 104) = 0.157 (+- 0.002), the values the ticket gives.
- silhouette on 1-D points (0, 1, 10, 11), clusters {0, 1} and {10, 11}: per sample 10.5-1 over 10.5 = 0.904762, 8.5/9.5 = 0.894737,
  0.894737, 0.904762; mean 0.899749; a singleton cluster gives s = 0.
- sensitivity representation: Y built as group means + 3 W exactly: Y - W b_W equals the group-means part to 1e-10.
- subsample reproducibility: draw calls {a+, b+, c-}, full calls {a+, b-, d+}: Jaccard 1/5 = 0.2, precision 1/3, recall
  1/3; empty draw, full has calls: Jaccard 0, precision NA, recall 0.
- tech-replicate agreement: three replicates with values (1, 2, 3) on every feature of one group: within-group SD 1.
- across-units interval: 10 values use quantile type 7, 2.5 and 97.5 percent; 4 values use the minimum and maximum.
- exemplar rule: the set with the most samples among sets running the full option list, ties by the alphabetically
  first id; fallback when no set runs the full list.
- a refused cell: "not computed: refused at <step>, <class>" exactly, never 0 or NA in a value column.

## Schema-check mode
- On a synthetic cell folder written by the test (all tables, `record.json`, `da-counts.tsv`): every check row `ok`.
- On the same folder with a column removed, a column renamed, or a text value in a numeric column: the matching row
  is `fail`, the others stay `ok`. The check output holds no value of any table, only file, column, expected type,
  count of cells that do not parse, and row count.

## Runs, spend
- Request 1 ("tiny check"): one script job, `Rscript .../scorer/run-scorer-tests.R` limited to the parse check of every
  scorer file and the package availability table (qvalue, lme4, testthat, jsonlite, digest) plus the PCA and
  truth-accuracy test files. Expected: parse passes, the five packages are present in the library, the two test files
  pass. Estimate 12 minutes of job time = 0.8 core-hours.
- Request 2 (all test files, one job): expected: all pass except possibly blind-writing defects of the first run
  (I expect one or two failures from code never executed). Estimate 14 job minutes = 0.9 core-hours.
- One correction pass (VAL-54: a test or script mechanics defect with no result) if request 2 fails: 0.9 core-hours.
- Ceiling 8 core-hours in total (core-h = job minutes x 4 / 60). Expected total about 2.6.

## Amendment, written with the tests and before any run (hand computation corrected where the first text was wrong)

The first text was written before the test data existed. Three predictions above were wrong and are replaced here; no run has happened.
- **Truth toy (replaces the first truth paragraph).** Positives P1 to P5 with theta +1, +1, -0.5, -1, +2; nulls N1 to N5; a scored
  reference negative R1; an excluded X1; P5 has no p (untested) and a stray TRUE call; Z9 is in no truth table. Calls scored: P1, P2,
  P4 true, P3 wrong sign, N1 and N2 on nulls: 6 calls, 3 false, FDP = 0.5. TPR = 3 / 5 = 0.6 with the baseline having tested P5, 3 / 4
  = 0.75 when it did not. Calls outside the reference set: 4 (N1, N2, R1, Z9). Errors over the tested positives (P1 to P4; P5 is
  untested): e = 0.5, -0.5, 1, 0: bias 0.25, RMSE sqrt(0.375) = 0.612372; nulls e = 0.1, -0.1, 0, 0, 0: bias 0, RMSE
  sqrt(0.02 / 5) = 0.063246; in a frame shifted by 0.1 the biases are 0.15 and -0.1.
- **Lin's concordance.** y = x + 1 gives 4/7 as written. The sign-flipped example is y = 3, 2, 1 (same mean as x), giving -1: for
  y = -x the CCC is not -1, because it penalises the shift in means (Pearson is -1).
- **LISI.** "Alternating labels on a line give a median between 1.6 and 2" is wrong: with perplexity 3 the weight sits on the two
  nearest neighbours, both of the other label, so the value is about 1.3. Replaced by the case with a closed form: 12 samples at
  one point, labels a b a b ..., all distances 0, uniform weights over the first 9 other samples in index order: the median is
  81/41 = 1.975610, the minimum 81/52 = 1.557692 (sample 10), the maximum 81/41. The separated-labels case stays at 1 (1e-6) and
  the weights' perplexity equals 3 within 1e-4.
- **Ratio words.** The `S` ratio of the halved matrix is 1 up to one unit in the last place, so its word is not asserted; the `D_w`
  word is "tighter" and the `D_b` word "not further apart".
- **Schema check, removed column.** The per-column rows of the other columns stay `ok`; the removed column is `fail: column missing`
  and one extra row `<order>` is `fail: order` (a removed or added column changes the declared order).
- **Technical-replicate test.** Three identical replicate columns among six samples: median SD 0 and median pairwise Pearson 1 (the
  correlation is on values centred over all six samples, so it is defined); three replicates (1,2,3)+f: SD 1.
- **PVCA.** Gating by n (24), by levels (3) and by aliasing, each with its message; the weighted mean of (1,0,0), (0,1,0) with weights
  3, 1 is (0.75, 0.25, 0); on a synthetic 48-sample set with a strong batch pattern the batch fraction exceeds 0.5 and the three
  fractions sum to 1.
- **Cell test.** A synthetic 8-sample, 60-feature completed cell (feature 1 = 0 2 4 6 | 10 12 14 16): D_w = sqrt(40/6) = 2.581989,
  D_b = 10, S = 3.872983, ratios 1; LISI "not computed: too few samples"; 4 calls of 60, histogram bins 4 and 56; pi0 "not computed:
  fewer than 100"; truth FDP 0, TPR 4/10, true null share 50/60. A refused cell: 4 rows, the exact refusal text, no zero.

## Amendment 2, after request k295-scorer-all-6ba16aba (run 46987053736; before the correction request)

Result: 38 tests, 32 passed, 3 failed (6 expectations); no error, no failure in the scorer code. All three are defects of the test text, found by the
first execution; the scorer files are unchanged.
- `true_null_share`: the test's helper looked for an empty `detail`; the row carries the explanation in `detail`. Test corrected.
- LISI, tied points: the amendment above was wrong for sample 10. The first nine others of samples 10, 11 and 12 are samples 1 to 9
  (nine others precede the gap), so every sample has the same neighbourhood counts and the minimum is 81/41, not 81/52. Test corrected: median,
  minimum and maximum are all 81/41 = 1.975610.
- Chance level: the ticket's "about 0.041, 0.0075, 0.076, 0.157" are rounded; the exact medians are 0.0423, 0.00749, 0.0768 and 0.1576. The
  definition `qbeta(0.5, q/2, nu/2)` is the ticket's and is unchanged; the test now compares with `qbeta` and with the ticket's values within
  an absolute 0.002 (0.0005 for 0.0075). (The test's earlier `tolerance` was relative.)
Request for the correction: one script job, all test files, about 0.75 core-hours; this is the one correction pass of the tests (VAL-54: test
mechanics, no result judged).

## Round 2 (Declaration read 2: SC-01 to SC-11, the 17 rulings, the plan file, the blind schema check), written before the code

Ceiling 10 core-hours for this round (core-h = job minutes x 4 / 60); about 0.8 per request, three requests expected (a tiny check of
the new files, all tests, one correction pass). Rulings applied as the auditor gave them; none goes to the owner. The expected answers of
the new tests, hand computed:

- **SC-01, k from the record** (`scKFromRecord`): a proteomics record with `k_proteomics$best_k = "1"` gives k = 1 for the assay `all`;
  `k_trx$k = "3"` gives 3; `k_omics$k = "2,2"` with assays pos and neg gives 2 and 2; "2,3" gives 2 and 3 in assay order; designs with
  `k_omics$factors` naming only pos (k 3) give pos 3 and neg 0 with the note "refused assay: kept without RUV"; `assay_without_factors`
  gives 0 for all with that note; option `none` gives 0; a non-none option with no k anywhere gives NA with "k not in the record", and
  S_df is then "not computed: k not in the record" while the m-PC values stay.
- **SC-02, option class from the plan:** class `w_in_model` with no W in `ruv.tsv`: partial R^2 and the sensitivity representation are
  "not computed: W not in the outputs" (no W-less model). Class `correcting` reads `matrix.tsv` for the test values; class
  `w_in_model` without a display table reads `matrix_pre_ruv.tsv` (the uncorrected values) with W. On the 8-sample design (y = 3g + 2b + e)
  with `matrix.tsv` = 2b + e (no group effect): group R^2 is 0 for `correcting` (to 1e-10) and 18/26 = 0.692308 for `w_in_model` with W =
  the batch dummy on the pre matrix. The class never depends on file presence.
- **SC-03, TPR numerator:** positives P1 to P3 (theta +1), all called with the right sign; the baseline tested only P1 and P2: the
  denominator is 2, the numerator 2 (P3's true call is outside), TPR = 1; `n_true_calls` stays 3; `n_true_calls_outside_denominator` = 1.
- **SC-04, truth keys** (`scTruthKeys`): adapter `featureKey` with a function mapping a1 to K1, a2 to K2 and a3 unmapped gives keys K1, K2,
  NA and `n_unmapped` 1 (an unmapped row is not scored and is counted); adapter `assay_feature` gives `<assay>:<feature_id>`; `identity`
  the feature id.
- **SC-05, frames per option and contrast:** E. coli-centred: E. coli keys (theta 0) with log2FC 0.2, 0.3, 0.4 give offset 0.3; yeast
  keys theta 1 with 1.5 and 1.3: uncentred errors 0.5, 0.3 (bias 0.4), centred 0.2, 0 (bias 0.1); with E. coli log2FC all 0.1 the offset is 0.1
  (computed per option and contrast, not a plan constant); without a `species` column the centred frame is "not computed: species not
  supplied". qPCR: tested th = 2, 4, 6 against t = 1, 2, 3: offset med(th) - med(t) = 2, centred errors -1, 0, 1, rmsd sqrt(2/3) = 0.816497,
  uncentred bias 2, RMSE sqrt(14/3) = 2.160247, n = 3; an untested gene and a gene with no qPCR value are left out.
- **SC-06, per-set truth rules:** Schurch (direction, no expected): S1 up, S2 up, S3 down (S4 changed with neither); N1, N2 null; calls S1 +,
  S2 -, S3 -, N1: 4 calls, 2 false, FDP 0.5, TPR 2/3 over the three with a sign, fold-change error over positives n = 0 (direction only,
  counted 3), S4 counted as "no sign". Quartet RNA mode: DEGs D1 (up) and D2 (down), a reference negative R1, an excluded X1; calls D1 +,
  D2 + (wrong sign), R1, X1 and a gene Z absent from the table: calls outside the reference = R1 and Z = 2; calls on the excluded = 1;
  wrong-sign calls on DEGs = 1 (reported apart); FDP "not applicable"; TPR 1/2. T-L4 mode: FDP not applicable, control false calls and
  reference wrong-sign counts reported. All-null mode: TPR not applicable, false-call count and rate. Two truths of one contrast (IonStar
  share and fold) give two sets of rows, the detail carrying the truth id. The true-null share is written only where every tested feature has a
  class; elsewhere "not applicable: the reference defines no complete null class".
- **SC-07, plan columns:** `scReadPlan` refuses an unknown option class or a missing required column and fills the defaults; `controls_untested`
  reaches the control-call rows ("not tested: the option leaves them out").
- **SC-08, nuisance:** partial R^2 is not gated by the two-per-level rule: a nuisance with one sample per level gives "not computable: no
  residual degrees of freedom" (df 0), not an eligibility message; q is written (1 for the 8-sample design; 2 with a second independent
  column; 1 with a second column that is a copy, by QR rank); the run rank within group of c(5, 3, 9, 1) in groups A A B B is 2, 1, 2, 1;
  the design samples match the matrix columns exactly or after lowercasing.
- **SC-09, the set layer:** unit median and interval of 1..10 are 5.5 and (1.225, 9.775); four units give min and max; the mean-ECDF KS of
  two units (0.1,0.3,..,0.9) and (0.2,0.4,..,1) is 0.1 and the median of the per-unit KS is 0.15 (0.1 and 0.2); the agreement table of three
  options has three pairs; ten draws against a full design reproduce `scSubsample` per draw with the across-draw interval; the pair
  summary reports all pairs and the pairs sharing nothing; the exemplar table follows the declared options and sizes; the table twin carries,
  per set and option, status, k, S_df ratio, S ratio, nuisance R^2, chance level of `none`, false and total calls, true calls and denominator;
  PVCA is written for the option, the baseline and (with W) the sensitivity representation on a 48-sample cell (batch fraction above 0.5).
- **SC-10, in-job execution:** `scScoreRuns` over a synthetic folder of cells writes `metrics.tsv`, `set-summary.tsv`, `exemplar.tsv`,
  `table-twin.tsv` and `set-unpaired.tsv` (a draw whose full-design partner is not in the folder is listed there, not scored); no table
  leaves except these.
- **SC-11, labels:** the rows carry "linear approximation of the test's model" when the plan says so; the PVCA row of a two-level group
  carries "two-level group: weakly estimated random effect"; a refused assay carries "refused assay: kept without RUV, scored with k = 0";
  a route that tests its supplied controls carries "used to estimate W: few calls by construction".
- **Blind schema check additions:** on synthetic folders: class `correcting` with equal `matrix` and `matrix_pre_ruv` hashes fails
  ("table hash identical"), different hashes pass; class `none` expects equal; `w_in_model` with a display expects the display to differ
  from `matrix`; design samples `S1..S8` against matrix columns `s1..s8` pass as "lowercased", a missing sample fails with the count of
  unmatched columns; truth-key coverage writes counts only (tested, mapped, in the truth, per contrast); a contrast label missing from
  the map fails and a mapped truth contrast without a truth file fails; no value of any table is written.

### Round 2, additions to the predictions above (committed before the first round-2 request)

- **Nuisance aliased with the group** (6.3: "where the nuisance factor is the group"): `scPartialR2` gives the nuisance status "aliased with the group:
  not computable" and keeps the group R^2 (18/34 on the 8-sample design).
- **Cell tests** use one informative feature (0 2 4 6 | 10 12 14 16) plus 59 constant ones (D_w = sqrt(40/6)) for the separation values, and 60
  identical rows of the 8-sample design for the R^2 and ratio tests (ratios only). `S_df` ratio of the correcting option with k = 1 against the
  baseline: sqrt(5/6) = 0.912871. The table twin of the toy set: base calls 4, false 0, true 4, denominator 10, TPR 0.4; option k 1.
- **Set layer on the toy set (three runs):** a draw identical to its full design has Jaccard 1; the agreement table has one pair (Jaccard 1);
  a folder where the base run is absent turns that run and its dependants into `scorer_error` rows ("not computed: scorer error (<class>)", the message
  as a sha256) and lists the draw in `set-unpaired.tsv`.
- **Plan checks on the toy set:** `none` with identical table hashes is ok, `correcting` with identical hashes fails ("table hash identical"); the
  design (upper-case names) matches the lowercase matrix columns; coverage 60 tested, 0 unmapped, 60 in the truth.
- **Requests:** (1) a tiny check: parse of every file, the PCA, truth and round-2 pure tests (about 0.8 core-hours); (2) all test files (about 0.9);
  (3) one correction pass for test-text or mechanics defects (about 0.9). Total expected about 2.6 against the ceiling of 10 core-hours.

### Round 2, result of the all-tests request (run 47001211984, commit 5c849d9b) and the correction pass

52 tests, 51 passed, 1 failed (2 expectations): the test helper `st()` looked for an empty `detail` on the `samples_matched` row, whose detail is
the match method. A defect of the test text; the scorer files are unchanged. Corrected by reading the row by measure; one correction request
(about 0.9 core-hours), expected 52 of 52.

## Round 3 (Declaration read 3, part 1: R3-01, 02, 03, 05, 06, 07 and the scorer side of 11), written before the code

One runner request (all test files), ceiling 4 core-hours, expected 0.9; no fixture re-run. Expected answers of the new pure tests:
- **R3-01:** a record with `assay_without_factors` TRUE and `k_omics$factors` = pos k 3 (neg absent) gives pos 3, neg 0 with the refused-assay note
  on neg only (the round-2 test that expected 0 for both was wrong and is replaced); with no factors recorded, both 0; with `ruv.tsv` rows giving k 2 for
  pos and 4 for neg and nothing in the record, k is 2 and 4.
- **R3-02:** lipid units u1..u10 in level L with variants N1 (S values 1..10) and N2 (101..110), one option: two summaries, medians 5.5 and 105.5, never
  one pooled median of 53 (n_units 10 each); the KS level table has two rows per option as well; design A against B likewise.
- **R3-03:** `scDeclaredLevel` gives `lipid_s0-u3` -> `lipid_s0`, `lipid_s3-u1` -> `lipid_s3`, `lipid_full` -> `lipid_full`, `tl4_c0` and `tl4_c2` (also
  with a `-u<n>` suffix) -> the set id, `tl4_h` -> `tl4_h`, `seqc-site2` -> `seqc`, `quartet_pairs-D5` -> `quartet_pairs`, `quartet_batch-b04` ->
  `quartet_batch`, `schurch_n6-d7` -> `schurch_n6`, and "" for `cox`, `p15`, `tmt`, `quartet_bal`, `schurch_full`, `tl4_a15`; `scReadPlan` fills a blank
  `level` this way and keeps a given one.
- **R3-05:** with `nuisance_readings` = "batch;side" the 8-sample design (batch 1 1 2 2 1 1 2 2, a second column side = c(L,H,L,H,L,H,L,H), orthogonal
  to batch and group) gives two readings, each partial R^2 from its own model with q 1 and df 5 (not one joint q 2, df 4): the batch reading equals the
  single-column value 0.5, the first reading keeps the plain detail "option", the second is "option [side]"; blank readings keep the joint model (q 2).
  A side that is a function of batch has its own reading, not absorbed.
- **R3-06:** a constant nuisance column (one batch in a unit) gives "no nuisance factor within a unit (one batch)" for partial R^2 and for the batch
  measures (silhouette, LISI, PVCA), never "aliased with the group" and no error.
- **R3-07:** `rep_from` = "batch,material" gives groups "b01_d5"; `rep_from` = "regex:^tl4_(b[0-9]+)_([a-z0-9]+)_[0-9]+$" on sample `tl4_b01_d5_1` gives
  "b01_d5"; with three runs per group the technical-replicate agreement (6.4.4) is computed for design A and a half-set (status computed, 6 groups).
- **R3-11 (scorer side):** `scContrastOrientation("E-C", "E-C", groups)` 1; reversed "C-E" against "E-C" -1; a hyphenated group (`H1E-B`, `H1E-C`):
  "H1E-B-H1E-C" against "H1E-C-H1E-B" -1; labels that do not name the same two groups: NA. A reversed label flips the sign of log2FC for the truth rows
  (a positive called with the app's sign is a true call only after the flip; one row `contrast_orientation` -1 is written); an undeterminable orientation
  gives "not computed: contrast orientation unknown" for the truth rows, not a silent score. `scCheckPrimary`: primary.txt "E-C" with primary "E,C" ok;
  "C-E" "fail: primary contrast reversed"; another pair "fail: not the declared primary"; the plan check writes both.
