# KIT-291 outcome: per-feature guards on the unwanted factors W for `groups_all_features` (GA)

Counted result of the declaration VAL-1141 (sha256 f741798f...d33b), scored once by `score-k291.R` e44c0fa5... (run 50204457038, request k291-score-counted-a376bdb9). Independent audit: VAL-1174 (Fable results audit; every one of the 288 classifications recomputed). The owner decided not to merge the guard code (VAL-1175); this branch stays as the evidence record. The default stays as decided separately (VAL-446, VAL-821, VAL-832): this ticket does not choose it.

## Case

**M4: neither guard is adoptable.** **M6 for G1:** the calibration did not reach the rule for the residual-degrees-of-freedom guard (d_min = 4 is the most restrictive grid value and still left 1 extreme error in 1,200 calibration data sets; the ticket fixes that case in advance: run at the most restrictive value and report M6). G2's threshold (c_max = 1.5) reached the rule (0 in 1,200). M7 does not apply: X6 passed (G0/GA, OR/OR and NO/NO each 1,200 of 1,200 rows equal on data sets 1 to 20; extended to every re-run data set by the audit, 17,244 of 17,244).

**Wording (K291R-03).** The result is "not adoptable at the strictest thresholds of each grid" (G1 at d_min 4, G2 at c_max 1.5). It is not "no guard fixes GA": the M4 row's phrase must not be quoted as a general claim.

## Design as run

L12 and M12, scenarios N0 N1 N2 E0 E1 E2, value-dependent missingness 5 % and 20 % (the `none` mask is structural: the guards are inert there), R = 400, design B (one route, DA calls G0, G1, G2, then the oracle); 6,932 re-run data sets (k > 0 in KIT-188's GA rows plus data sets 1 to 20), the skipped data sets taking KIT-188's GA rows. Family 288. Thresholds from calibration on seeds 601 to 700. Package `R/` equals 97276856 throughout; all counted jobs bound to 22aa43ea.

## Figures (section 6.4)

Classifications over the 144 of each guard (48 `none`-mask ones structurally "meets"):

| Guard | Meets | Fails | Not determined |
|---|---|---|---|
| G1 (residual df >= 4) | 131 | 6 | 7 |
| G2 (relative variance inflation <= 1.5) | 130 | 3 | 11 |

**G2.** A1 met: 0 extreme errors (error above 5 log2) on features that kept W, in all 24 masked conditions (9,600 data sets). A2 fails in three conditions, all L12 with 20 % missingness (mean worsening against G0; 97.5 % upper limit; lower limit at 0.025/288; margin):

| Scenario | Estimand | Mean | Upper | Lower | Margin |
|---|---|---|---|---|---|
| E1 | power loss | 0.0387 | 0.0432 | 0.0301 | 0.02 |
| E2 | power loss | 0.0347 | 0.0394 | 0.0258 | 0.02 |
| E2 | false discovery proportion | +0.0232 | 0.0281 | 0.0137 | 0.01 |

Power fell from 0.408 to 0.370 (E1) and 0.373 to 0.338 (E2); the false discovery proportion rose from 0.082 to 0.106 (E2). Not determined (11): any-call rate in 6 conditions (L12 vd5 N1, N2; L12 vd20 N2; M12 vd5 N1, N2; M12 vd20 N2), false discovery proportion in 3 (M12 vd5 E2; M12 vd20 E1, E2), power in 2 (M12 vd20 E1, E2). The gross-error margin meets everywhere. G2 moves about 8 % of features off W at 20 % missingness (4 % at c_max 2) and 1 % to 2 % at 5 %.

**G1.** A1 not met: 14 W-kept extreme errors in 5 conditions (L12 vd20 N2 6, L12 vd20 E2 3, L12 vd5 N2 2, L12 vd5 E2 2, M12 vd20 E2 1); none reaches 14 in one condition, so S5w never "fails" and 5 conditions are "not determined". Fails (6): power loss at L12 vd20 E1 (0.080) and E2 (0.073) and M12 vd20 E1 (0.039) and E2 (0.040); gross-error share at M12 vd20 N2 (+0.0123) and E2 (+0.0122) against +0.005. **Not determined (7), of which two are gross-error margins (K291R-06): the gross-error share at M12 vd20 N1 and E1**, besides the 5 S5w conditions. G1 moves 14 % to 19 % of features off W at 20 % missingness, and all 14 remaining extreme errors are on features with exactly 4 residual degrees of freedom, which its rule keeps.

**Data sets with any attributable extreme error** (KIT-188's S5, reported, not deciding), of 9,600 masked: GA 2,353; G1 34; G2 19; RUV off 26.

**Not produced.** `score-k291.R` scores the guards against GA (G0) and applies A1 to A3; it does not compute KIT-188-style F1, F2 or the paired S5 minus RUV off (D) against the oracle. The ticket's section 6.4 list of those figures is therefore not in this record beyond the S5 counts above; the per-data-set tables are in `counted/score/dataset.tsv` and `conditions.tsv` should the owner want them computed (it would be a new scoring pass, not a re-run).

## Caveats (audit section 5)

1. **Which zero is in-sample (K291C-09).** G2's calibration result (0 events in 1,200) is in-sample for the choice of c_max = 1.5. The counted result (0 in 9,600) is out-of-sample for the threshold, but the mechanism and both guards were designed by reading KIT-188's data sets 1 to 400, the same data sets counted here (K291-21). Neither zero is out-of-sample for both; together they cover each other. G1: 1 in 1,200 at calibration, 14 in 9,600 counted.
2. **Both thresholds are the strictest value of their grid.** G1's because no grid value reached the rule (M6); G2's because 1.5 was the only value with zero calibration events. The result is "not adoptable at d_min 4 and c_max 1.5", not "no guard can work".
3. **"A1 met" is about features that kept W.** Features moved off W are tested as RUV off tests them and keep RUV off's own rare extreme errors (counts above).
4. **What zero means.** Zero of 400 per condition bounds the rate below 0.92 % per condition (one-sided 97.5 %); it is not a proof of zero. The owner accepted this bar with its operating characteristic (VAL-449).
5. **The cost is averaged over all 400 data sets**, including those where GA estimated no factor and the guard cannot act. On the data sets where the guard acts the loss is larger than the condition mean.
6. **GA's own false discovery proportion at M12 is unchanged by a guard** (GA 0.19 to 0.20 at M12 with 20 % missingness in E1 and E2; G2 0.18 and 0.22). "Adoptable is not safe" (ticket 6.4) would have applied even to an adoptable guard.
7. **Scope.** Synthetic data from KIT-188's generator, two designs (L12, M12), value-dependent missingness at 5 % and 20 %, no technical replicates, the declared lipidomics and metabolomics route, significance by Storey q-values as KIT-188 scored it. No real data. The `none` mask was not run.
8. **Not determined is not equivalence:** 11 of G2's margins could not be shown within the margin; they are not evidence of no harm. The family of 288 includes 96 structural `none`-mask classifications, which makes the "fails" edge conservative.

## Mechanism (reported, never deciding)

All 5,580 extreme-error features of GA have 0 to 4 residual degrees of freedom after W (4,342 have 0) and a relative inflation above 1.5: the inferred near-singular-fit mechanism is supported, not refuted. On the counted data sets, looser bounds would have left W-kept extreme errors in 1 data set at c_max 2, 3 at 3, 13 at 5 and 65 at 10, and at d_min 1, 2, 3: 748, 227, 62.

## Cost and records

Counted total about 150 core-hours (stage 1 43.4, X6 read 2.11, gate 1 0.82, stage 2 102.3, scoring 1.04); the whole ticket 207.8 of 345 (`runs.tsv`). Gate 1 found G1 futile (4 events in 3 conditions) and G2 not; under P5 stage 2 ran with both arms. Process note: the X6 read and gate 1 had no ceiling row before they were sent (K291G-02); recorded in `runs.tsv`.
