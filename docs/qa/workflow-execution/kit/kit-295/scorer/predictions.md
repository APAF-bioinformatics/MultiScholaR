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
