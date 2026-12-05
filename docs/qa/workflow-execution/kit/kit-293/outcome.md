# KIT-293 outcome (sizing of the normalisation FDP excess, the standards' robustness, the next-best ordering)

Scored once by `score-k293.R` (run 46640482269, package commit 9a7c3e9d, no defect found, nothing re-scored), over the counted rows of runs 46573396223 and 46584832169 to 46626453720 and KIT-292's and
KIT-188's reused rows. Rules, families and critical values are those of `declaration.md` and the scorer's header. Synthetic data from KIT-188's generator, RUV off, E0 and N0 only, no missing
values except L-vd20. **No change to the route, option order, label or default is decided.** The result audit (RESULT-KIT-293) and the owner's reading are still to come; this file is the scorer's
output in words, not a product decision.

## Runs, cost and checks

| Request | Run | Content | Core-h |
|---|---|---|---|
| B0 | 46567394563 | blind lifecycle, parse, X7', X6 | 2.63 |
| 2 | 46573396223 | parse, reader check, L64 base A0+Nn, X1, Ln64, L64 N0 | 6.19 |
| 1 | 46584832169 | Ln6, Ln12, Ln6 N0 | 5.22 |
| 3 | 46584844097 | Lsh5, Lsh40, Lsh40up | 9.29 |
| 4 | 46595449205 | Lf100, Lf400 | 5.92 |
| 6 | 46609076634 | Mn6 (M0 and M1), Mn20, Mn6 N0 | 4.38 |
| 5 | 46604594897 | L64 Q2 variants | 8.20 |
| 7 | 46620499779 | M168s, M168s N0 | 6.53 |
| 8 | 46626453720 | L64 D7, L64 VD 20 % | 5.62 |
| scoring | 46640482269 | `score-k293.R` | 0.94 |
| **Total** | | against 70.9 expected, 83.7 ceiling, 85 accepted | **54.92** |

- Reader check 24 of 24 values reproduce RESULT-KIT-292 R.3 to four decimals; **X1** 0 differing columns in 91 on A0 L64 (80 rows), A0 M168s (120), S0 against KIT-292's IT (10), A0u (80) and the Q2 unit's A0 (80).
- X3 (stop arms, 1,590 journeys) 0 failing; X3 for the alternatives (2,014, reported) 0 failing; X4 (set form, 8,048 rows) 0 failing; X8 80 of 80 and ID-I, ID-I_Q2 pass in every counted job; no instrument row, no duplicate row.
- All counted units ran without error (0 of 650 with an error).

## 1. Ordering per regime (6.4)

Mean paired FDP excess over the oracle, averaged over the scored E0 conditions (score, SE). Bonferroni z = 3.102 over the 26 pairs; "holds" needs a resolved pooled step and no resolved reversal in any
scored condition. The sign pattern lists the conditions in the order given with each pair ("!" marks a condition-level resolution at the same z).

**L (lipidomics with standards; conditions base, n6, n12, n64, sh5, sh40, f100, f400)**
Order: **IT, Sc, Qn, CL; Nn last (inadmissible)**. Every step holds.

| Method | Score (SE) | Worst condition | Admissible |
|---|---|---|---|
| IT (None, ITSD ticked) | 0.0009 (0.0017) | 0.0094 | yes |
| Sc | 0.0203 (0.0022) | 0.0503 | yes |
| Qn | 0.0577 (0.0030) | 0.1189 | yes |
| CL (Cyclic Loess) | 0.0736 (0.0032) | 0.1504 | yes |
| Nn (None, ITSD unticked) | 0.0518 (0.0115) | 0.1221 | **no: mean power 0.071 below the oracle's** (-0.395 at 2 x 6, -0.162 at 2 x 12) |

Steps (pooled difference later minus earlier, lower limit; pattern over the 8 conditions): IT-Sc 0.0193 (0.0116) `+! - + +! + +! + +`; Sc-Qn 0.0374 (0.0264) `+! + + +! + +! +! +!`; Qn-CL 0.0159 (0.0081) `+! + - +! + +! + +`;
IT-Qn 0.0567, IT-CL 0.0726, Sc-CL 0.0533 all hold. In n6 IT is slightly behind Sc and Qn (second pattern entry negative, not resolved). Nn is tied with Sc, Qn and CL on excess (excess does not separate it) and is placed last by
the power rule alone; no S1 failure in any regime.

**M0 (metabolomics without standards; base, n6, n20)**
Order: **CL, Qn; then Sc and Nn (both inadmissible, tied with each other)**. CL ahead of Qn holds (0.0183, lower limit 0.0035, pattern `+ + +`, no condition resolved alone). Qn is tied with Sc and with Nn; Sc and Nn are tied.

| Method | Score (SE) | Admissible |
|---|---|---|
| CL | 0.0234 (0.0038) | yes |
| Qn | 0.0417 (0.0055) | yes |
| Sc | 0.0695 (0.0144) | no: power 0.115 below the oracle's |
| Nn | 0.1103 (0.0235) | no: power 0.136 below the oracle's |

**M1 (metabolomics with standards; base, n6)**
Order: **IT, CL, Qn; then Sc and Nn (inadmissible, tied)**. IT ahead of CL holds, marginally (0.0231, lower limit 0.0005, pattern `+! +`). CL-Qn holds (0.0215, 0.0027). Qn is tied with Sc and Nn; CL with Sc and Nn.
Scores IT 0.0075 (0.0049), CL 0.0245 (0.0046), Qn 0.0461 (0.0070), Sc 0.0772 (0.0169, power 0.145 below), Nn 0.1235 (0.0307, power 0.181 below).

**Prediction check (ticket 6.4, written before the result):** L a clear order: met. M0 and M1 likely tied, whole or in part: **only in part**. The M order resolves at the top (CL ahead of Qn; IT ahead of CL, barely); what is tied is the lower end (Qn, Sc, Nn).

Per-condition mean FDP excess over the oracle (n data sets; E0 none), and S1 at N0 (all means within 0.044 to 0.056, no S1 class fails):

| Condition | CL | IT | Qn | Sc | Nn |
|---|---|---|---|---|---|
| L-base | 0.0684 (100) | 0.0012 (100) | 0.0531 (100) | 0.0173 (100) | 0.0376 (40) |
| L-n6 | 0.0072 | 0.0092 | 0.0055 | 0.0029 | 0.0826 |
| L-n12 | 0.0158 | 0.0012 | 0.0180 | 0.0075 | 0.1221 |
| L-n64 | 0.1324 | -0.0015 | 0.1025 | 0.0400 | 0.0615 |
| L-sh5 | 0.0193 | -0.0099 | 0.0179 | 0.0109 | 0.0311 |
| L-sh40 | 0.1429 | 0.0018 | 0.1039 | 0.0503 | 0.0220 |
| L-sh40up (corner, reported, not scored) | 0.5170 | 0.0052 | 0.5213 | 0.5165 | 0.0244 |
| L-f100 | 0.1504 | 0.0094 | 0.1189 | 0.0226 | 0.0518 |
| L-f400 | 0.0522 | -0.0038 | 0.0415 | 0.0109 | 0.0058 |
| M-base | 0.0449 (100) | 0.0119 (40) | 0.0590 (100) | 0.0969 (100) | 0.0953 (40) |
| M-n6 | 0.0042 | 0.0031 | 0.0332 | 0.0574 | 0.1516 |
| M-n20 | 0.0212 | n/a | 0.0331 | 0.0541 | 0.0840 |

(Power minus the oracle's, mostly within 0.01 of 0; large only for Nn at 2 x 6 (-0.395), 2 x 12 (-0.162), 4 x 6 (-0.361) and Sc at 4 x 6 (-0.282); all values in `scoring/pool.tsv`.)

## 2. Scaling and sweeps (6.5; family 9, z 2.773)

Largest design minus smallest (L: 2 x 64 against 2 x 6; M0: 4 x 20 against 4 x 6), difference of mean excess (SE): **rises** for CL 0.1252 (0.0103), Qn 0.0971 (0.0101), Sc 0.0371 (0.0084); **not resolved** for IT -0.0107 (0.0061) and Nn -0.0211 (0.0494).
M0: CL 0.0170 (0.0101), Qn -0.0001 (0.0152), Sc -0.0034 (0.0392), Nn -0.0675 (0.0582), all not resolved (the metabolomics range is 6 to 20 per group). The curve of CL in group size (n6, n12, base 32, n64: 0.0072, 0.0158, 0.0684, 0.1324) has KIT-188's shape.

Sweeps against the base (reported, not deciding; difference of mean excess, SE): at 5 % changed features CL -0.049 (0.008), Qn -0.035, IT -0.011; at 40 % CL +0.075 (0.012), Qn +0.051, Sc +0.033, IT +0.001; moving 40 % from balanced to all up raises CL by 0.374 (0.012), Qn 0.417, Sc 0.466, IT 0.003 (0.005);
100 features per assay CL +0.082 (0.018), Qn +0.066, Sc +0.005, IT +0.008; 400 features CL -0.016 (0.008), Qn -0.012, Sc -0.006, IT -0.005. IT does not move with share, balance or features; the feature-fitted methods do.

## 3. Standards (Q2, 6.6; family 18; L base, data sets 1-40)

| Variant | IT excess over OR | Excess class | IT against CL | Verdict |
|---|---|---|---|---|
| Q-k2 (2 standards per assay) | 0.0025 | meets | ahead | robust |
| Q-k1 (1 standard per assay) | 0.0168 | not determined | ahead | degraded |
| Q-n2 (noise SD 0.5) | 0.0331 | not determined | not resolved | advantage not shown |
| Q-d1 (1 of 5 carries +1 log2) | 0.1277 | fails | worse | **breaks** |
| Q-k2d1 (1 of 2 carries +1) | 0.7626 | fails | worse | **breaks** |
| Q-dall-025 (all 5 +0.025) | 0.0171 | not determined | ahead | degraded |
| Q-dall-05 (all 5 +0.05) | 0.0530 | fails | not resolved | advantage not shown |
| Q-dall-10 (all 5 +0.10) | 0.2174 | fails | worse | **breaks** |
| Q-dall-25 (all 5 +0.25) | 0.6961 | fails | worse | **breaks** |

- **Break-even drift: +0.05 to +0.10 log2, crossing about +0.055 (inferred, not a classification).** The rule's output is +0.10, the first level at which IT is resolvably worse (bracket +0.05, where IT's advantage over cyclic loess is already not shown); IT's advantage is shown at +0.025, not shown at +0.05 and reversed at +0.10. Degradation begins at +0.025 (degraded). With the five ideal standards of KIT-292 IT's excess is 0.0012.
- Other dimensions: break point **Q-d1** (one of five standards carrying a +1 log2 group step), degradation point **Q-k1** (a single standard per assay: excess 0.0168, not determined at R = 40). Two standards without drift stay robust; noise doubled to SD 0.5 loses the advantage (not shown). Power of IT is within 0.002 of the oracle's except Q-k2d1 (-0.083).
- The statement for the Methods the evidence supports: IT alone beats cyclic loess here while the standards carry no common group shift of more than a few hundredths of a log2 unit; a group-dependent standard (common drift between +0.05 and +0.10 log2, crossing about +0.055 inferred, or a one-in-five standard at +1 log2) makes it worse than cyclic loess.

## 4. Where cyclic loess's benefit should show (6.7)

- **D7 (intensity-dependent per-sample distortion, sigma 0.1 and 0.25 log2; family 8, z 2.734; 40 data sets):** IT is **ahead** of A0 at both levels (difference -0.064 and -0.053); its excess is 0.0049 (meets) at 0.1 and 0.0116 (not determined) at 0.25. Sc is ahead (-0.049, -0.053; excess 0.0199, 0.0116); Qn is not resolved at 0.1 (-0.008) and ahead at 0.25 (-0.014; excess 0.061, 0.051). The distortion did not produce a regime where cyclic loess beats IT.
- **L-vd20 (20 % value-dependent missing values; family 3, z 2.394):** IT is **ahead** of the shipped route (difference -0.0499); A0's excess 0.0527 **fails** the +0.025 edge, IT's 0.0028 **meets** it. At missing values "ITSD then cyclic loess" is no longer cyclic loess alone, and the shipped route's excess is still the larger.
- Both are one construction each, ideal-shaped standards (noise SD 0.25, no drift) and a smooth distortion: not a prediction for a given study.

## 5. Limits (ticket 17) and what is not decided

Synthetic data, one generator; ideal standards except in Q2; class-specific response, saturation and missing standards are not modelled; standards quality varied at the L base only; metabolomics varied in group size only (6 to 42 per group) and
its precision at M is low (the M0 and M1 steps are marginal); one-factor-at-a-time sees no interactions except the corner; the generator's shift SD 0.5 decides how bad "None" looks (its failure here is the power loss at 6 to 12 per group);
the ordering is a pooled statement and not a prediction for a study. **Not decided here:** any change of option order, label, default, the "Recommended" marking (VAL-459), the Methods wording (VAL-41); those are the owner's, in separate tickets. Items for the owner: the Q2 class "advantage not shown" and the tie
display order CL, Qn, Sc, IT, Nn were decided before scoring (declaration, B0-03, B0-04); the ID-I count in B0 (20 for 18 predicted) is recorded in `lifecycle/predictions.md`.

## Result-audit register (RESULT-KIT-293-20261201; recorded in this records-only commit; no script, row or result changed)

- **RS-01** `runs.tsv`: the commit column of the scoring rows read 487c6c83; the request bound 9a7c3e9d. Corrected.
- **RS-02** (minor, protocol, disclosed) The 47-case X6 of the declared scorer first ran in request 2's parse step, after the declaration commit (acceptance criterion 2 says before it). It ran before any simulation of that request, with no outcome visible, and passed 47 of 47. A recorded minor deviation.
- **RS-03** The power sentence in section 1 omits the larger gaps: at 4 x 6 IT -0.044, Qn -0.056, CL -0.028 (every method loses 0.03 to 0.06 power against the oracle); at 4 x 20 Sc -0.054, Nn -0.046; at 2 x 6 Qn -0.036, IT -0.030, CL -0.018.
- **RS-04** The 2 x 6 note: IT is also behind cyclic loess there (0.0092 against 0.0072), none of it resolved, and its power gap (-0.030) is larger than cyclic loess's (-0.018). At 6 per group no method shows an advantage: the lipidomics order is a property of the larger designs.
- **RS-05** "The feature-fitted methods move" over-generalises scale: scale does not move with 5 % share (-0.006, SE 0.006) or with features per assay (+0.005, -0.006); it moves with 40 % share (+0.033) and with balance (+0.466).
- **RS-06** D7: "cyclic loess does not beat IT" holds on the FDP excess. Cyclic loess's benefit shows only in power at sigma 0.25: IT -0.0071 against A0 -0.0002 (Sc -0.0074). Small, but it is the effect D7 was added to look for (VAL-464).
- **RS-07** The break-even drift is stated as the bracket +0.05 to +0.10 log2, crossing about +0.055 (inferred), not "+0.10": IT's advantage is shown at +0.025, already not shown at +0.05, reversed at +0.10. The Methods and help text should carry that bracket as the tolerance users can check.
- **RS-08** Nn by excess alone (0.0518) would sit between scale and quantile; the power rule alone places it last, and that rests on the generator's per-sample shift SD 0.5 (section 5).
