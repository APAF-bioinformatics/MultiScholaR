# KIT-303 decision table (Q3's input; stage 2 counted run scored: runs 46734019463 to 46734173283, scoring 46748044685)

Revision of 2026-12-02 after the result audit (RESULT-KIT-303-20261202, R-01 to R-05): adds the (a1) + (d1) column (Tc), the restated recommendation of rule 7.7, the M2 precision note, the P5 table and the limpa table with C4. The scorer's outputs are unchanged and committed beside this file.

Bound to staging 772ef79b8. Cells P0, P1, P2, P3 (R = 200, 200, 200, 100), L2 and M2 (R = 1,000); masks none, mcar2, mcar10, vd10, vd25; k at the planted 2; every feature a potential control. Contrast = arm minus the oracle's own result on the same data (KIT-185 5.7 bands: FDP and null rate material +0.010, serious +0.025; power loss material 0.02, serious 0.10). Class null05/FDP: ok = no material effect, ? = not determined, MAT = material, SER = serious, n/d = not determinable (FDP margin above 0.010). Power loss > 0 = fewer planted effects detected than the oracle. **T0** = the legacy test as shipped, on C7 (the remedy of record); **Ta1** = (a1) df and variance by k; **Tc** = (a1) + (d1), Ta1 with features of d - k < 3 not tested; **Tb** = the declared test (W as covariates on uncorrected values).

| Cell | Mask | Oracle null05 / FDP | T0 null05 / FDP | class | Ta1 null05 / FDP | class | Tc (a1+d1) null05 / FDP | class | Tb null05 / FDP | class | power loss T0 / Ta1 / Tc / Tb | Ta1 / Tc not tested |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| P0 | none | 0.050 / 0.050 | 0.081 / 0.113 | SER/SER | 0.050 / 0.051 | ok/ok | 0.050 / 0.051 | ok/ok | 0.050 / 0.051 | ok/ok | -0.015 / 0.001 / 0.001 / 0.001 | 0.000 / 0.000 |
| P0 | mcar2 | 0.050 / 0.050 | 0.083 / 0.118 | SER/SER | 0.051 / 0.052 | ok/ok | 0.051 / 0.052 | ok/ok | 0.050 / 0.050 | ok/ok | -0.016 / 0.001 / 0.001 / 0.002 | 0.000 / 0.000 |
| P0 | mcar10 | 0.050 / 0.050 | 0.094 / 0.143 | SER/SER | 0.055 / 0.059 | ok/ok | 0.055 / 0.059 | ok/ok | 0.051 / 0.052 | ok/ok | -0.022 / 0.001 / 0.002 / 0.009 | 0.000 / 1.490 |
| P0 | vd10 | 0.050 / 0.051 | 0.096 / 0.150 | SER/SER | 0.055 / 0.059 | ok/ok | 0.054 / 0.057 | ok/ok | 0.051 / 0.051 | ok/ok | -0.024 / 0.008 / 0.024 / 0.018 | 11.900 / 86.780 |
| P0 | vd25 | 0.050 / 0.050 | 0.120 / 0.214 | SER/SER | 0.061 / 0.070 | MAT/MAT | 0.058 / 0.064 | ok/MAT | 0.052 / 0.053 | ok/ok | -0.038 / 0.020 / 0.073 / 0.048 | 45.685 / 260.925 |
| P1 | none | 0.050 / 0.050 | 0.114 / 0.192 | SER/SER | 0.050 / 0.051 | ok/ok | 0.050 / 0.051 | ok/ok | 0.050 / 0.051 | ok/ok | -0.050 / 0.004 / 0.004 / 0.004 | 0.000 / 0.000 |
| P1 | mcar2 | 0.050 / 0.050 | 0.120 / 0.206 | SER/SER | 0.051 / 0.053 | ok/ok | 0.051 / 0.053 | ok/ok | 0.050 / 0.051 | ok/ok | -0.056 / 0.006 / 0.013 / 0.012 | 0.030 / 61.525 |
| P1 | mcar10 | 0.050 / 0.050 | 0.147 / 0.274 | SER/SER | 0.058 / 0.063 | ok/MAT | 0.054 / 0.057 | ok/ok | 0.050 / 0.050 | ok/ok | -0.081 / 0.014 / 0.147 / 0.062 | 14.435 / 1080.300 |
| P1 | vd10 | 0.050 / 0.050 | 0.141 / 0.263 | SER/SER | 0.056 / 0.061 | ok/? | 0.053 / 0.055 | ok/ok | 0.051 / 0.053 | ok/ok | -0.072 / 0.020 / 0.109 / 0.046 | 80.845 / 772.795 |
| P1 | vd25 | 0.051 / 0.050 | 0.180 / 0.361 | SER/SER | 0.062 / 0.071 | MAT/MAT | 0.055 / 0.058 | ok/ok | 0.053 / 0.058 | ok/ok | -0.095 / 0.046 / 0.222 / 0.084 | 211.685 / 1416.365 |
| P2 | none | 0.050 / 0.051 | 0.190 / 0.377 | SER/SER | 0.051 / 0.052 | ok/ok | NA / NA | no feature left | 0.051 / 0.052 | ok/ok | -0.124 / 0.027 / NA / 0.027 | 0.000 / NA |
| P2 | mcar2 | 0.050 / 0.051 | 0.196 / 0.392 | SER/SER | 0.053 / 0.054 | ok/ok | NA / NA | no feature left | 0.051 / 0.052 | ok/ok | -0.141 / 0.043 / NA / 0.067 | 9.990 / NA |
| P2 | mcar10 | 0.051 / 0.050 | 0.243 / 0.485 | SER/SER | 0.059 / 0.064 | ok/MAT | NA / NA | no feature left | 0.056 / 0.070 | ok/MAT | -0.182 / 0.100 / NA / 0.117 | 177.840 / NA |
| P2 | vd10 | 0.051 / 0.051 | 0.226 / 0.457 | SER/SER | 0.056 / 0.058 | ok/ok | NA / NA | no feature left | 0.055 / 0.063 | ok/? | -0.151 / 0.073 / NA / 0.067 | 127.610 / NA |
| P2 | vd25 | 0.051 / 0.053 | 0.295 / 0.564 | SER/SER | 0.060 / 0.067 | ok/? | NA / NA | no feature left | 0.061 / 0.086 | ?/SER | -0.182 / 0.106 / NA / 0.060 | 233.455 / NA |
| P3 | none | 0.050 / 0.050 | 0.069 / 0.087 | MAT/SER | 0.050 / 0.050 | ok/ok | 0.050 / 0.050 | ok/ok | 0.050 / 0.050 | ok/ok | -0.021 / 0.001 / 0.001 / 0.001 | 0.000 / 0.000 |
| P3 | mcar2 | 0.050 / 0.050 | 0.070 / 0.090 | MAT/SER | 0.051 / 0.051 | ok/ok | 0.051 / 0.051 | ok/ok | 0.050 / 0.050 | ok/ok | -0.022 / 0.001 / 0.001 / 0.002 | 0.000 / 0.000 |
| P3 | mcar10 | 0.050 / 0.050 | 0.077 / 0.104 | SER/SER | 0.054 / 0.056 | ok/ok | 0.054 / 0.056 | ok/ok | 0.051 / 0.052 | ok/ok | -0.031 / 0.003 / 0.003 / 0.009 | 1.060 / 1.060 |
| P3 | vd10 | 0.050 / 0.049 | 0.079 / 0.112 | SER/SER | 0.053 / 0.056 | ok/ok | 0.053 / 0.055 | ok/ok | 0.050 / 0.051 | ok/ok | -0.033 / 0.008 / 0.013 / 0.016 | 77.120 / 154.070 |
| P3 | vd25 | 0.050 / 0.051 | 0.098 / 0.164 | SER/SER | 0.059 / 0.065 | ok/? | 0.056 / 0.061 | ok/? | 0.051 / 0.052 | ok/ok | -0.052 / 0.025 / 0.043 / 0.042 | 275.010 / 540.510 |
| L2 | none | 0.050 / 0.054 | 0.083 / 0.125 | SER/SER | 0.052 / 0.058 | ok/ok | 0.052 / 0.058 | ok/ok | 0.051 / 0.058 | ok/ok | -0.096 / 0.012 / 0.012 / 0.013 | 0.000 / 0.000 |
| L2 | mcar2 | 0.050 / 0.055 | 0.085 / 0.131 | SER/SER | 0.053 / 0.061 | ok/ok | 0.053 / 0.061 | ok/ok | 0.052 / 0.059 | ok/ok | -0.104 / 0.013 / 0.013 / 0.019 | 0.000 / 0.000 |
| L2 | mcar10 | 0.050 / 0.055 | 0.101 / 0.173 | SER/SER | 0.060 / 0.077 | ?/MAT | 0.060 / 0.077 | ?/MAT | 0.056 / 0.070 | ok/MAT | -0.134 / 0.024 / 0.024 / 0.063 | 0.001 / 0.264 |
| L2 | vd10 | 0.050 / 0.055 | 0.099 / 0.171 | SER/SER | 0.059 / 0.074 | ok/MAT | 0.057 / 0.070 | ok/MAT | 0.053 / 0.062 | ok/ok | -0.131 / 0.017 / 0.022 / 0.042 | 8.065 / 19.855 |
| L2 | vd25 | 0.050 / 0.056 | 0.133 / 0.275 | SER/SER | 0.070 / 0.107 | MAT/SER | 0.065 / 0.092 | MAT/SER | 0.056 / 0.074 | ok/MAT | -0.193 / 0.012 / 0.028 / 0.068 | 37.643 / 82.530 |
| M2 | none | 0.050 / 0.062 | 0.095 / 0.171 | SER/SER | 0.053 / 0.069 | ok/? | 0.053 / 0.069 | ok/? | 0.053 / 0.068 | ok/? | -0.259 / 0.013 / 0.013 / 0.015 | 0.000 / 0.000 |
| M2 | mcar2 | 0.050 / 0.057 | 0.098 / 0.180 | SER/SER | 0.054 / 0.066 | ok/? | 0.054 / 0.066 | ok/? | 0.053 / 0.065 | ok/? | -0.275 / 0.017 / 0.017 / 0.026 | 0.003 / 0.008 |
| M2 | mcar10 | 0.050 / 0.060 | 0.119 / 0.255 | SER/SER | 0.063 / 0.092 | MAT/MAT | 0.062 / 0.088 | MAT/MAT | 0.056 / 0.067 | ok/? | -0.311 / 0.000 / 0.001 / 0.037 | 0.314 / 3.664 |
| M2 | vd10 | 0.051 / 0.060 | 0.114 / 0.244 | SER/SER | 0.061 / 0.090 | ?/MAT | 0.059 / 0.081 | ok/? | 0.055 / 0.073 | ok/? | -0.287 / 0.005 / 0.006 / 0.023 | 5.157 / 11.610 |
| M2 | vd25 | 0.051 / 0.060 | 0.159 / 0.384 | SER/SER | 0.072 / 0.130 | MAT/n/d | 0.065 / 0.105 | MAT/SER | 0.059 / 0.097 | ok/MAT | -0.319 / -0.017 / -0.013 / 0.001 | 20.129 / 39.936 |

**Notes.**
- **M2's "?" is a precision limit, not a demonstrated harm.** At none and mcar2, M2's FDP for Ta1 and Tb is "not determined", not "not determinable": the margins are 0.0048 to 0.0050 (R = 1,000) and the point contrasts +0.006 to +0.009, so the upper limits (0.011 to 0.014) cross 0.010. "Not calibrated" there means "not shown to be within +0.010 at R = 1,000", not "shown to be inflated". Only Ta1 at vd25 is "not determinable" (margin 0.0104).
- **Tc in P2:** with d = 4 and k = 2 every feature has d - k = 2 < 3, so (d1) at floor 3 leaves nothing to test (shown as "no feature left"). (d1) is unusable in 6-sample designs.
- Power loss is the planted effects the arm fails to detect compared with the oracle; T0's negative loss is the inflated test calling more.

## The restated recommendation (rule 7.7: P-5 failed on the incomplete strata)

Prior recommendation: (a1) as the legacy switch's test, with the UVR-059 warning kept and its figures updated. Against the table:
1. **(a1) alone** removes the inflation on complete data and at low missingness in every proteomics shape and L2 (null05 and FDP "ok" at none and mcar2), at a power cost that is small except in 6-sample designs (P2 0.027 at none, 0.106 at vd25; M2 0.013). Under heavy value-dependent missingness it is only a partial fix: P0 and P1 at vd25 stay "material" (null05 0.061 and 0.062, FDP 0.070 and 0.071), L2 vd25 FDP 0.107 and M2 vd25 FDP 0.130 stay material to serious.
2. **(a1) + (d1)** (Tc) calibrates P1 at mcar10, vd10 and vd25 (0.055 / 0.058 at vd25) and P0 at vd25 for null05 (FDP 0.064 still material); it does nothing in L2 and M2 (few features lie below the floor) and is unusable in P2. It costs power in P1 (about the loss of the features not tested).
3. **The declared test Tb** is calibrated in the proteomics shapes at every mask measured (P0, P1, P3 at vd25 included) but not under heavy missingness in the small shapes (P2 and M2 FDP, L2 FDP at vd25). This is consistent with VAL-491 (the default is factors in the model).
4. **Restated:** keep (a1) as the legacy switch's test where the design is nested in RUV's replicate sets (and refuse otherwise, VAL-492), with the warning's figures taken from this table (complete data and low missingness: close to nominal; high missingness: still optimistic, P0 vd25 0.061 against 0.050); offer (d1) as a refinement only where d - k >= 3 is common (not for 6-sample designs); do not apply (a1) to technical-replicate designs (see the P5 table); the lipid/metab leak with all-feature controls (L1 and M1) is not a test property and is not fixed by (a1) or (b) (the owner's separate decision on the control rule). The choice among (a1), (a1)+(d1), (b) and (c) remains the owner's (Q3).

## P5 (technical replicates; reported, not deciding; 2 groups x 4 units x 2 injections, replicate sets = units, test with duplicateCorrelation; R = 100; answers OQ-2 condition 3)

| Mask | Oracle null05 / FDP / power | T0 (C7) | Ta1 | Tb | power loss T0 / Ta1 / Tb |
|---|---|---|---|---|---|
| none | 0.051 / 0.053 / 0.921 | 0.047 / 0.046 / 0.909 | 0.032 / 0.023 / 0.882 | 0.048 / 0.047 / 0.916 | 0.012 / 0.039 / 0.005 |
| mcar2 | 0.051 / 0.053 / 0.920 | 0.047 / 0.046 / 0.906 | 0.031 / 0.023 / 0.877 | 0.049 / 0.048 / 0.915 | 0.013 / 0.042 / 0.005 |
| mcar10 | 0.050 / 0.050 / 0.912 | 0.044 / 0.042 / 0.889 | 0.028 / 0.018 / 0.849 | 0.050 / 0.051 / 0.903 | 0.023 / 0.063 / 0.009 |
| vd10 | 0.050 / 0.051 / 0.907 | 0.044 / 0.042 / 0.867 | 0.028 / 0.019 / 0.814 | 0.048 / 0.046 / 0.893 | 0.040 / 0.092 / 0.014 |
| vd25 | 0.050 / 0.049 / 0.882 | 0.041 / 0.040 / 0.780 | 0.026 / 0.016 / 0.699 | 0.049 / 0.048 / 0.850 | 0.102 / 0.183 / 0.032 |

**Reading.** Today's test (T0 on C7) is not anti-conservative in the technical-replicate design (null05 0.041 to 0.047, FDP 0.040 to 0.046, against the oracle's 0.050 to 0.051); (a1) makes it clearly conservative (null05 0.026 to 0.032, FDP 0.016 to 0.023) and loses power (0.039 to 0.183 against the oracle, 0.183 at vd25, against 0.102 for T0); Tb is calibrated (0.048 to 0.050) with power near the oracle's. So (a1) must not be applied to technical-replicate designs: for OQ-2 condition 3 the option "no adjustment" is the measured one (and no inflation warning applies there); (b) is the better test for that design. One cell, k at the truth.

## Limpa correction mode (null05 at p < 0.05; 230 runs per cell; the table with C4, which the scorer's `limpa-PL303.tsv` left out; R-01)

| Cell | Ceiling (true factor in the model) | T0 (today) | Ta1 | Tb (covariates) | T0 - Ta1 (P-L predicted) | Ta1 - ceiling |
|---|---|---|---|---|---|---|
| C0 | 0.048 | 0.075 | 0.061 | 0.050 | 0.014 (0.014) | +0.013 FAIL |
| C1 | 0.049 | 0.060 | 0.054 | 0.049 | 0.006 (0.006) | +0.006 ok |
| C2 | 0.048 | 0.080 | 0.066 | 0.050 | 0.015 (0.014) | +0.017 FAIL |
| C4 | 0.049 | 0.079 | 0.065 | 0.051 | 0.014 (0.014) | +0.016 FAIL |
| C7 | 0.048 | 0.065 | 0.056 | 0.048 | 0.009 (0.009) | +0.008 ok |
| S1 | 0.048 | 0.139 | 0.088 | 0.059 | 0.051 (0.046) | +0.040 FAIL |
| S4 | 0.049 | 0.154 | 0.091 | 0.060 | 0.064 (0.055) | +0.042 FAIL |

P-L passes in 7 of 7 cells (T0 - Ta1 within 0.010 of the formula). **Ta1-limpa is above the ceiling by more than 0.010 in 5 of 7 cells (C0, C2, C4, S1, S4)**: (a1) removes about half to two-thirds of the correction mode's excess and reaches the ceiling only where the excess was small (C1, C7). Td equals T0 within 0.004. P-L2 (per-protein df) failed in 12 of 21 rows because `dpcDE`'s nominal df is the same for every protein; the cause of T0's excess beyond the formula is open (a candidate: the correction is unweighted while `dpcDE` fits with precision weights; a unit-weights check is prepared, not sent).

## Reported cells L1 and M1 (R = 400; masks none and vd10; reported, not deciding), null05 / FDP / power:

| Cell | Mask | Oracle | T0 (C7) | Ta1 | Tb | T0 null controls (Sn) | Ta1 null controls (Sn) |
|---|---|---|---|---|---|---|---|
| L1 | none | 0.050 / 0.054 / 0.999 | 0.067 / 0.088 / 0.999 | 0.062 / 0.079 / 0.999 | 0.062 / 0.078 / 0.999 | 0.054 / 0.060 / 0.999 | 0.050 / 0.054 / 0.999 |
| L1 | vd10 | 0.051 / 0.053 / 0.991 | 0.100 / 0.171 / 0.992 | 0.094 / 0.156 / 0.991 | 0.095 / 0.156 / 0.990 | 0.055 / 0.063 / 0.991 | 0.051 / 0.055 / 0.990 |
| M1 | none | 0.049 / 0.053 / 1.000 | 0.084 / 0.128 / 0.999 | 0.082 / 0.125 / 0.999 | 0.082 / 0.125 / 0.999 | 0.051 / 0.055 / 1.000 | 0.049 / 0.052 / 1.000 |
| M1 | vd10 | 0.049 / 0.054 / 0.997 | 0.205 / 0.349 / 0.995 | 0.202 / 0.345 / 0.994 | 0.195 / 0.337 / 0.994 | 0.050 / 0.056 / 0.996 | 0.048 / 0.053 / 0.996 |

With controls restricted to the planted nulls the excess disappears (Ta1 0.050 / 0.054 at L1 none; 0.049 / 0.052 at M1 none); with all features as controls neither (a1) nor the declared test Tb removes it, and it grows with missingness (M1 vd10 T0 0.205 / 0.349). The leak (other features' group effects reaching each null contrast through W) is an inference made after reading the stage 1 rows; its test (these arms) passed all its predictions.
