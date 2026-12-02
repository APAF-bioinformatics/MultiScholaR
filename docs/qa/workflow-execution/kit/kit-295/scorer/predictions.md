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
