# KIT-292 outcome (scoring run 46556609507 on 3f6158d4; scored once, no scorer defect found after scoring)

The rules are frozen in the bound, hashed scorer (`score-k292.R`, SHA-256 in `runs.tsv`: `classB2`, `classAgainst`, `armWord`, FAMILY 13, EDGE_FDP 0.025, EDGE_S1 0.075), not in the
git-ignored ticket (r1.3 SHA-256 16cc0cf2b965eb636c536c61175d013964790ed8488af1c03057aede6c732fee). Synthetic data from KIT-188's generator; no product change is decided.

## Checks
- X1 (the replay): A0 against KIT-188's NO rows and OR against its OR rows, 92 columns, **0 differences** in L64 (A0 240 rows, OR 40) and M168 (60, 60); in B2, OR's per-family `lost` equals A0's in 200 of 200 families.
- X3: 0 of 550 journeys removed a sample (stop arms); 0 of 750 for B3's arms (reported). X4 (set form): 0 failing in 3,140 rows, including all 100 data sets at VD 20 % in B2. X7: TRUE (parse checks of runs 46513040547 and 46525826471).
- Identities: ID-F and ID-C 18 of 18 and 18 of 18 (B0, byte-equal); ID-I at mask none 26 of 26 (B0 6, B1 20; largest |dlogFC| 3.6e-14, calls identical); ID-X 58 of 58 at none, VD 20 % and N0 (B0 18, B1 40; largest 1.4e-14). B0 is a lifecycle on data sets 401-403; its X4 FALSE rows (33) were a check-wording defect (declaration).

## Attribution (ticket 6.4)
- **Attributed by identity: cyclic loess compared with exact removal of the sample shift** at mask none in both cells, and at every mask at M168 (no ITSD): the filter, the correlation step and ITSD are identities there (ID-F, ID-C, ID-I, ID-X held); ID-X (X = OR) held at VD 20 % at M168 and L64.
- **L64, E0, VD 20 % (B2, data sets 1-100): ITSD's share is "less than half".** D = FDP(A0) - FDP(OR) = 0.0518 on these data sets (A0 0.1027, OR 0.0509), **and D > 0 holds** (the premise of the rho-w equivalence, BR1-03). mean(w) = 0.0248, SE 0.00217, interval 0.0184 to 0.0312 (t 2.960 on 99 df, level 0.025/13): the lower limit is above 0. Point share rho = 0.021 (I 0.1016 against A0 0.1027), Fieller interval -0.014 to 0.055: ITSD removes about none of the excess (the interval includes 0 and excludes 0.5).

## Mechanism (B1, data sets 1-20, E0 none; reported, not deciding)
| Cell, arm | slope of null logFC on row mean | slope on neighbours' planted effects | s2 / true | null t mean | null t SD | lag-1 correlation of null t |
|---|---|---|---|---|---|---|
| L64 A0 (= I) | -0.0212 | -1.73 | 0.990 | -0.058 | 1.112 | 0.139 |
| L64 OR (= X) | -0.0008 | -0.15 | 1.005 | 0.003 | 1.003 | -0.013 |
| M168 A0 | -0.0007 | -1.39 | 0.978 | -0.009 | 1.044 | 0.072 |
| M168 OR (= X) | 0.0005 | -0.02 | 1.000 | 0.011 | 0.992 | 0.009 |
A0's null features carry an intensity-dependent shift (L64) and a shift tied to neighbouring planted effects (both cells), with over-dispersed, neighbour-correlated null t and no deflated variance: the pattern of H1 (the loess absorbing part of the group differences), not of a variance-prior mechanism.

## B3 (family 13; FDP excess over OR at E0 none on data sets 1-100 against +0.025; S1 at N0 none on data sets 1-25 against 0.075)
| Cell, arm | FDP excess over OR | upper / Bonferroni lower | class | S1 | upper / lower | class | word | power (arm / OR) |
|---|---|---|---|---|---|---|---|---|
| L64 Qn (quantile) | 0.0531 | 0.0612 / 0.0410 | fails | 0.0491 | 0.0538 / 0.0419 | meets | does not avoid the excess | 0.9965 / 0.9983 |
| L64 Sc (scale) | 0.0173 | 0.0243 / 0.0068 | meets | 0.0481 | 0.0526 / 0.0413 | meets | avoids the excess | 0.9984 / 0.9983 |
| L64 IT (ITSD alone) | 0.0012 | 0.0065 / -0.0067 | meets | 0.0468 | 0.0513 / 0.0398 | meets | avoids the excess | 0.9982 / 0.9983 |
| M168 Qn | 0.0590 | 0.0715 / 0.0403 | fails | 0.0521 | 0.0583 / 0.0423 | meets | does not avoid the excess | 0.9964 / 0.9993 |
| M168 Sc | 0.0969 | 0.1331 / 0.0429 | fails | 0.0526 | 0.0642 / 0.0346 | meets | does not avoid the excess | 0.9911 / 0.9993 |
| M168 MC (median centring) | 0.0562 | 0.0736 / 0.0302 | fails | 0.0534 | 0.0593 / 0.0444 | meets | does not avoid the excess | 0.9989 / 0.9993 |

## Reading
At these designs the excess is not specific to cyclic loess among the app's options in M168: quantile, scale and location-only median centring all show it there (fail). At L64 quantile fails; ITSD alone and scale avoid it (both classifications meet). Median centring and scale at M168 are harness or ill-posed references (Scale crosses zero there). No default or wording is changed: any change returns to the owner.

## Limits
Synthetic data, two cells, effects of +1 or -1 log2 on 20 % of the features, E0; RUV off; the exact removal of the generator's per-sample shift as the oracle's handling; B3 compares whole alternative routes with OR under KIT-188's rules in these designs only; data sets 1-100 reused (K292-11). B0's blindness did not match its enumerated outputs at the ID-I VD 20 % row (declaration ruling 2).
