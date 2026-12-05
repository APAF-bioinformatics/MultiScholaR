# KIT-314 Part C: frozen predictions (committed before any simulator request)

Directions are the ticket's (P1 to P7, r2.2 section 5.2). Magnitudes below are derived from degrees-of-freedom arithmetic and the variance inflation of the group contrast; they apply to every script because every script's centre has 2 groups x 6 samples (n = 12): residual degrees of freedom d = 10 under `~ 0 + group`. Arm 17 results are not used (none exists for these cells); where the ticket asks for a number tied to arm 17 it is stated as "equals arm 17" (P1).

## Arithmetic
| Layout | rank(X1) | residual df of arm 51 | group-contrast variance inflation 1 / (1 - R2) |
|---|---|---|---|
| none (arm 1) | 2 | 10 | 1 |
| B0 balanced, 2 batches | 3 | 9 | 1 |
| S8 layout, 4+2 / 2+4 (B1, BP, BU) | 3 | 9 | 1.125 (R2 = 1/9) |
| BC strong, 5+1 / 1+5 | 3 | 9 | 1.8 (R2 = 4/9) |
| BM, 6 batches of 2 | 7 | 5 | 1 |

Per-feature power of an ordinary two-sided t test at alpha 0.05 with the effect fixed so that arm 1 (d = 10) has power p0 (non-central t; moderation by limma or edgeR shrinks the df effect, so these are upper bounds on the loss):

| p0 (arm 1) | B0 | S8 layout | BC strong | BM |
|---|---|---|---|---|
| 0.3 | 0.294 | 0.267 | 0.185 | 0.253 |
| 0.5 | 0.491 | 0.447 | 0.304 | 0.420 |
| 0.7 | 0.689 | 0.639 | 0.450 | 0.601 |
| 0.9 | 0.893 | 0.855 | 0.668 | 0.819 |

## Predictions (per script, S1 to S4, both assays of S4; "power" is the power over the generated true set)
- **P1 B1.** Arm 51 equals arm 17 row by row (exact in S1 and S3; within 1e-12 in S4 and S2 as the lifecycle test states); FDP at the ceiling, about 0.05; power at arm 17.
- **P2 B0.** Arm 51 FDP 0.05 +/- 0.02; power below arm 1's by the df loss alone: -0.006 at p0 0.3, -0.009 at 0.5, -0.011 at 0.7, -0.007 at 0.9 (table); read as not P at the 0.05 margin.
- **P3 BP25 and BP50.** Arm 51 FDP above 0.05 and rising with the mislabelled share (BP50 above BP25), between arm 1 and arm 17 where the cell has an undeclared effect to separate; power between arm 1 and arm 17. Expected F in BP50 in every script.
- **P4 BU.** Arm 51 leaves FDP above nominal (undeclared factor untouched), above 0.07; arm 52 FDP within 0.02 of arm 7's; arm 52 power not below arm 7's by more than the df cost (about 0.04 at p0 0.5 for the S8 layout) and its gain over arm 7 smaller than in C0 because W overlaps the declared batch (largest canonical correlation between W and the batch indicators recorded per run; predicted above 0.3 median).
- **P5 BC and BM.** Estimable. BC power for arm 51: 0.30 at p0 0.5 (0.45 at 0.7, 0.67 at 0.9), i.e. a loss of about 0.20 at p0 0.5 (P at the 0.05 margin); BM power 0.42 at p0 0.5 (0.60 at 0.7), a loss of 0.05 at p0 0.3, 0.08 at 0.5, 0.10 at 0.7 and 0.08 at 0.9 (P at the 0.05 margin from p0 0.5 up; borderline at 0.3); FDP near 0.05 +/- 0.02 in both. In BM the extended k limit (n - rank(X1) - 1 = 4) can refuse arm 52's k on some seeds: those seeds are scored as arm 1 and counted.
- **P6 BN and BA.** The rule returns `aliased` on every seed in every script; no arm runs; refused seeds = 1,000 of 1,000 per cell and script.
- **P7 C3 and C4.** Arms 51 and 52 FDP no worse than arm 1's by more than 0.02; power loss equal to the B0 line (df cost). C4: FDP is the false-call share of a null set, arm 51 at its nominal level.
A prediction that fails is reported as the result, not repaired.
