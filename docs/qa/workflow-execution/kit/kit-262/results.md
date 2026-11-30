# KIT-262 M3: results (decision table and the figures that sit beside K1)

Source: run 45924666030 (scoring, once, on the union of `j1` to `j7`; scripts hashed as declared; `score/s2/*.tsv` as printed). Simulated lipid data; C1 is measured against the present rule P on the same data sets; **C1 minus P**; margins are the declared ones (null cells 0.10 on the share of data sets with any false call; effect cells 0.05 on the mean false-discovery proportion); one-sided 0.05 in each cell. Figures marked (audit) were recomputed by the auditor from the committed unit rows (`AUDIT-KIT-262-m1m2-20261127.md`, "M3 result audit"), not written by the scorer. Nothing is computed here.

**Limits that belong beside every figure:** measured without the sample-correlation filter; data sets where the filter would remove a sample are not covered (VAL-396). One generator with one unwanted factor, two equal groups, error rates at 12 and 24 samples only (caps 2 and 3), the legacy route, one filter setting, no internal standards acting in the stress cells; no statement about real data. The partial-match guard's limit and VAL-400's rule are in `outcome.md`.

## 1. The decision table (`m3-verdicts.tsv`)

| Cell | Samples | Data sets | Endpoint | C1 minus P | Statistic | One-sided 95 % bounds | Margin | Label |
|---|---|---|---|---|---|---|---|---|
| N-r | 12 | 100 | share with any call | -0.0100 | Tango z -3.496 | -0.0436 to 0.0166 | 0.10 | NW |
| N-s | 12 | 100 | share with any call | 0 | Tango z -3.333 | -0.0263 to 0.0263 | 0.10 | NW |
| N-w | 12 | 250 | share with any call | -0.0560 | Tango z -6.179 | -0.0898 to -0.0269 | 0.10 | NW |
| S-N | 24 | 250 | share with any call | +0.0280 | Tango z -3.456 | 0.0028 to 0.0568 | 0.10 | NW |
| E-r | 12 | 200 | mean FDP | -0.0108 | Johnson t -78.57 (skewness -2.47) | -0.0143 to -0.0074 | 0.05 | NW |
| E-s | 12 | 200 | mean FDP | -0.0136 | Johnson t -69.77 (skewness -1.96) | -0.0171 to -0.0100 | 0.05 | NW |
| E-p | 12 | 300 | mean FDP | -0.0127 | sign-flip t -24.51 (skewness -0.049) | -0.0169 to -0.0084 | 0.05 | NW |
| E-g | 12 | 200 | mean FDP | -0.0118 | Johnson t -53.90 (skewness -1.77) | -0.0157 to -0.0079 | 0.05 | NW |
| E-w | 12 | 200 | mean FDP | -0.0571 | Johnson t -16.34 (skewness -2.64) | -0.0746 to -0.0395 | 0.05 | NW |
| S-E | 24 | 200 | mean FDP | +0.0192 | sign-flip t -3.083 (skewness -0.883) | 0.0026 to 0.0357 | 0.05 | NW |

`p_signflip` beside Johnson's verdict (reporting only): 9.9999e-06 (the minimum with 100,000 sign vectors) in E-r, E-s, E-p, E-g and E-w, 0.00056 in S-E; the Berger-Boos p of the null cells is 0.005 (N-r, N-s, N-w) and 0.00511 (S-N). Every cell has all planned data sets valid; 0 error rows by arm (P or C1), 0 instrument rows, `owner_asked` FALSE everywhere; VAL-400's zero-spread rule was not triggered (the effect-cell SDs are 0.029 to 0.150, audit).

**Outcome row, verbatim (`m3-outcome.tsv`):** `K1 | C1 NW in all deciding cells and gain shown in M2: to adopt C1 in a later implementation ticket | a_gain_m2 TRUE | falsifier_failures 0 | e11_failures 0`. **What "NW" means:** non-inferiority at the declared margins, shown one-sided at 0.05 in each of the ten cells (intersection-union); it is neither equivalence nor superiority.

## 2. Power: C1 detects fewer planted features (`m3-power.tsv`: share of planted features called, paired difference with its 95 % interval)

| Cell | Power under P | Power under C1 | C1 minus P | 95 % interval |
|---|---|---|---|---|
| E-r | 0.689 | 0.574 | -0.115 | -0.150 to -0.081 |
| E-s | 0.677 | 0.570 | -0.108 | -0.136 to -0.080 |
| E-p | 0.658 | 0.536 | -0.122 | -0.149 to -0.094 |
| E-g | 0.673 | 0.563 | -0.110 | -0.142 to -0.078 |
| E-w | 0.568 | 0.444 | -0.123 | -0.157 to -0.089 |
| S-E | 0.586 | 0.509 | -0.077 | -0.103 to -0.051 |

C1 loses 10.8 to 12.3 points of power in the 12-sample designs and 7.7 points in S-E. On the 12-sample designs that is about 1.1 to 1.4 points fewer false discoveries (5.7 in E-w) for about 11 to 12 points less power: a more conservative operating point. The scorer's table is the source; the reading is the audit's.

## 3. How often each rule ran RUV (`m3-coverage.tsv`: data sets of the cell, Wilson 95 % interval)

| Cell | Data sets | RUV under P | RUV under C1 | C1's choice differs from P's | Rescued (P without RUV) | Re-ranked | Median percentage P / C1 |
|---|---|---|---|---|---|---|---|
| N-r | 100 | 100 | 100 | 45 (0.356 to 0.548) | 0 | 45 | 8 / 2 |
| N-s | 100 | 100 | 100 | 49 (0.394 to 0.587) | 0 | 49 | 10 / 2 |
| E-r | 200 | 200 | 200 | 83 (0.349 to 0.484) | 0 | 83 | 10 / 2.5 |
| E-s | 200 | 200 | 200 | 94 (0.402 to 0.539) | 0 | 94 | 9 / 2 |
| E-p | 300 | 300 | 300 | 161 (0.480 to 0.592) | 0 | 161 | 10 / 2 |
| E-g | 200 | 200 | 200 | 91 (0.387 to 0.524) | 0 | 91 | 10 / 3 |
| N-w | 250 | 250 | 250 | 106 (0.364 to 0.486) | 0 | 106 | 10 / 4 |
| E-w | 200 | 200 | 200 | 91 (0.387 to 0.524) | 0 | 91 | 10.5 / 4 |
| S-N | 250 | **7** (0.014 to 0.057) | **217** (0.820 to 0.904) | 211 (0.794 to 0.884) | 210 | 1 | 2 / 16 |
| S-E | 200 | **1** (0.0009 to 0.028) | **163** (0.755 to 0.863) | 163 (0.755 to 0.863) | 162 | 1 | 19 / 15 |

The medians for P in S-N (2) and S-E (19) rest on only 7 and 1 data sets with RUV. (Reconciled 2026-11-30 from the committed unit rows: P's median percentage in the eight 12-sample cells is 8, 10, 10, 9, 10, 10, 10, 10.5, i.e. 8 to 10.5, not the audit's "8 to 10"; rescued counts S-N 210 and S-E 162, as the scorer wrote.) In the eight 12-sample cells P never lost RUV, so C1 can only re-rank there. In the stress cells (the 24-sample design most favourable to rescue among the six M2 cells, cell 79) the comparison is mostly "RUV at C1's choice" against "the assay kept uncorrected by the present rule" (KIT-242).

## 4. The stress cells: C1 is measurably worse than P, inside the margins

Null cell S-N: share of data sets with at least one call at q < 0.05: 2.4 % under P, 5.2 % under C1 (audit), difference +2.8 points (one-sided 95 % bounds 0.28 to 5.68 points; margin 10). Effect cell S-E: mean FDP 3.8 % under P, 5.7 % under C1 (audit), difference +1.9 points (bounds 0.26 to 3.57 points; margin 5). Among the data sets C1 rescued (`m3-changed.tsv`): S-N any-call difference +0.033 (Newcombe 95 % interval -0.005 to 0.075; 11 data sets with a call only under C1, 4 only under P); S-E FDP difference +0.0236 (-0.0007 to 0.0480).

## 5. Changed data sets (`m3-changed.tsv`; data sets in which C1's choice differs from P's; reported beside the cell averages)

| Cell | Changed data sets | Estimate (C1 minus P) | 95 % interval |
|---|---|---|---|
| N-r (any call) | 45 | -0.022 | -0.116 to 0.059 |
| N-s (any call) | 49 | 0 | -0.073 to 0.073 |
| N-w (any call) | 106 | -0.132 | -0.220 to -0.046 |
| E-r (FDP) | 83 | -0.0261 | -0.0351 to -0.0171 |
| E-s (FDP) | 94 | -0.0289 | -0.0369 to -0.0209 |
| E-p (FDP) | 161 | -0.0236 | -0.0327 to -0.0145 |
| E-g (FDP) | 91 | -0.0260 | -0.0356 to -0.0163 |
| E-w (FDP) | 91 | -0.1254 | -0.1678 to -0.0830 |
| S-N (any call) | 211 | +0.033 | -0.005 to 0.075 |
| S-E (FDP) | 163 | +0.0235 | -0.0007 to 0.0477 |

## 6. Calibration by abundance third (`m3-calibration.tsv`: rejection rate at raw p < 0.05 among null features; nominal 0.05; percentile-bootstrap 95 % intervals over data sets, B = 10,000)

- 12-sample cells where P is conservative (N-r, N-s, E-r, E-s, E-p, E-g): P 0.027 to 0.037, C1 0.020 to 0.029; C1 minus P -0.005 to -0.011, every interval below 0.
- Where P is anti-conservative (N-w, E-w): P 0.083 to 0.107, C1 0.062 to 0.083; C1 minus P -0.019 to -0.024, every interval below 0. C1 is closer to nominal but still above it.
- Stress cells: both rules at most 0.044. S-N: C1 minus P -0.0077 (lower third, interval -0.0158 to -0.0001), -0.0014 and +0.0022 (middle and upper, intervals include 0). S-E: +0.0011 (lower; includes 0), **+0.0071** (middle; 0.0015 to 0.0126) and **+0.0106** (upper; 0.0055 to 0.0153): C1 above P in the middle and upper thirds, still below 0.05.

## 7. Residual degrees of freedom (`m3-resid-df.tsv`; the counted test uses n - g degrees of freedom, VAL-289)

| Samples | Rule | Data sets with RUV | k used (min to max) | k at the cap | Median residual df (n - g - k) | Residual df <= 1 |
|---|---|---|---|---|---|---|
| 12 | P | 1,550 | 1 to 2 | 1,470 | 8 | 0 |
| 12 | C1 | 1,550 | 1 to 2 | 1,470 | 8 | 0 |
| 24 | P | 8 | 1 to 3 | 3 | 20 | 0 |
| 24 | C1 | 380 | 1 to 3 | 375 | 19 | 0 |

**Inferred, not tested:** after RUV-III-C the test counts n - g residual degrees of freedom although k factors were removed (VAL-289); at n = 24 and k = 3 that is 22 counted against 19 left, which would make RUV-corrected tests slightly anti-conservative; it may contribute to C1's excess in the stress cells (audit).

## 8. E10 (`m3-e10.tsv`; stress cells: the journey's "no usable percentage" against the direct M2-form sweep before between-sample normalisation; McNemar counts with Newcombe's interval)

| Cell | Data sets | Both without RUV | Journey only | Direct only | Both with RUV | Difference | 95 % interval |
|---|---|---|---|---|---|---|---|
| S-E | 200 | 194 | 5 | 0 | 1 | +0.025 | -0.0002 to 0.0583 |
| S-N | 250 | 241 | 2 | 6 | 1 | -0.016 | -0.0450 to 0.0097 |

Consistent with M2's cell 79 (39 of 40 without RUV under P). The difference, if any, is M2's limit (no between-sample normalisation).

## 9. What these figures say together (the audit's reading)

C1 qualifies under the declared rule (non-inferiority at the declared margins in all ten cells). On this generator, recovering RUV in the stress cells gave more false calls and less power than leaving the assay uncorrected; on the 12-sample designs C1 trades about 11 to 12 points of power for about 1.1 to 1.4 points fewer false discoveries. K1's text ("to adopt C1 in a later implementation ticket") is the declared mapping, not a finding of benefit.

## 10. Draft Methods sentence (VAL-41 wording, for the owner to edit)

"In simulations (12 and 24 samples, two groups; one unwanted factor), judging the automatic RUV search's admissibility test at the number of factors the application will use, instead of at the full curve's elbow, was not worse than the present rule at the declared margins (+10 points of data sets with any false call; +5 points of mean false-discovery proportion; one-sided 0.05 in each of ten designs), with 8 to 12 points less power; the two 24-sample designs gave slightly more false calls than the present rule, inside the margins; the measurement did not include the sample-correlation filter."
