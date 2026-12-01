# KIT-303 stage 2 lifecycle record (runs 46728389567 main and 46728384518 limpa; package commit e76e68c4f, code-identical to 772ef79b8)

Predictions: `predictions-stage2.md` (committed before the send). Seeds 1 to 3. Cost: main job 21.2 job-min = 1.41 core-hours,
limpa 16.3 job-min = 1.09 core-hours; 2.5 against 3.9 + 1.0 expected (8.0 + 2.0 ceiling). Running total 2.5 of 105.

## Outcome against the predictions

| Check | Result |
|---|---|
| L-1 (T0 on S, O, N reproduces KIT-210's committed rows exactly, P0, P2, L2, M2, L1, M1, P5, `none` and `vd10`, seeds 1 to 3) | **PASS, 105 of 105** |
| L-9 (`quad-k303.R`) | **PASS**: 0.080831, 0.115445, 0.194933, 0.080603, 0.091691 (expected 0.0808, 0.1155, 0.1949, 0.0806, 0.0917; largest difference 5.5e-5); oracle at k = 0 0.04999 to 0.05000; Ta1 0.05000; Td 0.0751, 0.0965, 0.1343, 0.0765, 0.0850 |
| L-3, L-4, L-5, L-6, L-2u | PASS (L-4 passed in 12 of 12 where exercised; every replicate had a feature with d - k < 1 at vd25) |
| L-2 | FAILED, instrument defect: the planted fit had homogeneous variances, so `df.prior` was Inf and the hand p NaN. Repaired in `sim-k303.R` (per-feature scales); no result involved |
| L-3b | FAILED in P2 only (3 of 3), instrument defect: the wrong k (4) equals d in P2, so nothing is testable and nothing differs. Repaired (a wrong k of k - 1) |
| **L-8** (Ta1 on S equals Tb on N to 1e-8 at `none`) | **FAILED in every cell and replicate (18 of 18, 0 of 3 in P5 not run): max |dp| 1.9e-5 to 8.2e-5 in P0, 3.6e-5 to 4.3e-4 in P2, 3.7e-4 to 1.1e-3 in L2, 9e-5 to 5.7e-4 in M2, 5e-5 to 6.0e-4 in L1, 1.1e-4 to 4.1e-4 in M1.** Unpredicted outcome. |
| Units | all 18 + 3 completed, `da_errors` 0, Tb never refused |
| Limpa L-L1 (T0 with the sweep's k and controls equals the package's correction-mode call through the store, 1e-8), L-L2, L-L3, L-L4 | **PASS on the first send** (p difference 0; sweep k 2, 2, 1) |

## L-8: what the failure is (recorded; nothing weakened)

The identity (a1) = (b) on complete data predicted equality to 1e-8. It holds to about 1e-4 in p (largest 1.1e-3), not to 1e-8. This is
a result, not a mechanics defect: the instrument ran, both tables exist, and the check can pass (it is the same code path as L-1).
Inference, not tested: Tb's W comes from `computeProtRuvModelFactors` / `runOmicsRuvFactors` (the controls CENTRED, the declared design),
whereas the shipped correction's W (`RUVIII_C_Varying`) is formed from the controls' raw values and so contains their group-mean part
(the same part that, in L1 and M1, the auditor's leak explanation points to); the contrasts are therefore near but not identical.
The consequence for the ticket: (a1) and (b) are NOT identical on complete data in practice; they agree to about 1e-4 in p. The
prediction "Tb equals Ta1 to 1e-8" of `predictions-stage2.md` (L1 and M1 reported cells) fails as stated and is judged as failed in the table.

## Timing and the limpa re-cost gate

Limpa: 9 runs, 77.8 s total, mean 8.64 s per run (single core); 1,610 runs x 8.64 s = 13,900 s = 3.86 core-hours + 2 requests x 0.87 set-up
+ scoring 0.3 = 5.9 core-hours < the 10.0 ceiling: **the gate passes**.
Main (check mode, so an upper bound for the counted run): per replicate 128 s (P0, 5 masks), 109 s (P2), 30 s (L2), 23 s (M2), 29 s (L1, 2 masks), 29 s
(M1, 2 masks), 250 s (P5), one core each; set-up of a 4-vCPU job is about 13 to 15 minutes (0.87 core-hours), more than the 0.67 of KIT-210's counted wave.
