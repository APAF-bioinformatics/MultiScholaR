# KIT-303 stage 2: rulings, added predictions and the lifecycle predictions (committed before any stage 2 send)

Stage 1 results are in `stage1/` (commits `2a032737d`, `7aa31e9ed`, `f601a55d6`, `a77a13ca5`). No stage 2 or limpa data exist
at this commit. The rulings below are the coordinator's, 2026-12-02, after the plan auditor's "Stage 1 read".

## Rulings recorded

1. **Stage 1 ran locally.** It was small stdlib python3 reads of committed files, done after the scripts and predictions
   were committed. The ticket (section 5) said one runner job. Accepted by the coordinator as a deviation; the evidence is
   unaffected; 0 core-hours were spent on it.
2. **P-L stays as committed** (the coordinator's interpretation, for the result audit to check; the auditor agrees). The
   withdrawal clause existed to prevent double counting if `dpcDE` already allowed for the removed factors. It does not:
   `voomaLmFitWithImputation` lowers df only for proteins with imputed observations, a different quantity. The committed P-L
   values (T0 - Ta1 within 0.010 of 0.014, 0.014, 0.014, 0.006, 0.009, 0.046, 0.055 in C0, C2, C4, C1, C7, S1, S4) are judged as
   committed; a failure is informative.
3. **P-L2 (added before the limpa send; labelled "after the stage-1 KIT-124 read", not pre-registered blind).** The KIT-124
   arm 10 - arm 8 differences in S2 are about twice the formula at d = n - p (C0 0.0262, C2 0.0282, C4 0.0272 against 0.0137; S1
   0.0762 against 0.0455), consistent with DPC's df loss for imputed observations lowering many proteins' d (inferred). P-L2
   predicts from each protein's own `dpcDE` residual df: the T0 null rate of a cell = the mean over planted-null proteins of
   `rate(d_i, k)` (unmoderated formula of `formula.py`), and T0 - Ta1 = that mean minus 0.05; judged within 0.010 of the
   observed. Recorded per protein: the nominal `df.residual`, the imputation flag (any sample with no observed precursor), the
   planted-null flag, and the raw p of T0, Ta1 and Td (`proteins303-*.tsv.gz`). Ta1-limpa is reported split by "any imputed
   observation: yes / no" (inferred: -k on top of DPC's df loss may over-correct slightly for imputed proteins).
4. **P-K(1) excludes the two S4 cells** (the S2 limpa S4 cell and the S4 simulator S4 cell: arm 8 against arm 2 off by
   +0.0176 and -0.0157; the first is anti-conservative and not explained by an under-estimated k). **Adjacent finding, recorded,
   not KIT-303's to fix:** limpa's covariates mode (W in the model, the recommended default) is anti-conservative in the S2 S4
   cell (arm 8 0.0663 against the ceiling arm 2 0.0487, mean_k 2.63) and slightly in S2 cell S1 (+0.011 at d = 4), consistent with
   KIT-124's record that S2 arm 4 fails in every cell but C3.
5. **Budget.** The stages 1 to 3 ceiling is raised to **104.6 core-hours, stop line 105**, for the added L1 and M1 reported
   cells (expected +3.4, ceiling +4.9). This is a scope addition by ruling, not a change to obtain a pass. The 1.0 core-hour
   stage-1 ceiling was not used (stage 1 ran locally).
6. **Corrections.** `runLipidsDA` and `runMetabolitesDA` are live, through `runLipidsDAFn <- runLipidsDA`
   (`R/utils_workflow_lipid_declarations.R:89-90`) and `runMetabolitesDAFn` (`R/utils_workflow_metab_declarations.R:78-79`); the
   grep for `runLipidsDA(` missed the alias. The S4 helper paths (`func_lipid_s4_da_analysis_methods.R:156`,
   `func_metab_s4_da_methods.R:160`) are classified live or dead in stage 4. The stratum share quoted in `stage1/stage1-summary.md`
   is my definition (share of the rise of S over S0 in null rate or FDP carried by the `rd_eq` stratum, weighted by tested
   features: `w_eq x (rd_eq stratum difference) / (filt difference)`); the auditor's 16, 32, 80, 21, 31 % used another weighting.

## Added predictions: the L1 and M1 reported cells (made AFTER reading the L1 and M1 rows; labelled so)

The leak explanation (other features' group effects reaching each null feature's contrast through the group-mean part of
RUV-III's W, because the controls carry group effects) is an **inference made after reading the data, not a pre-registered
hypothesis**; these predictions are its falsification test. Cells L1 and M1 are REPORTED, not deciding (the family of 180 and
its bands were declared before stage 1); masks `none` and `vd10`; R = 400, seeds 1 to 400 (so S, O and N reproduce KIT-210's
rows); arms T0 (S, C7), Ta1, Tb, and the controls restricted to the planted nulls (`Sn` the shipped correction, `C7n` the C7
reference, each with T0 and Ta1).

| | Ta1, all-feature controls (null05 at `none`) | Tb | T0, null controls | Ta1, null controls |
|---|---|---|---|---|
| L1 | 0.064 +- 0.006 | equals Ta1 to 1e-8 at seeds 1 to 3 | about the df formula, 0.054 (+- 0.005) | within +0.005 of the oracle |
| M1 | 0.082 +- 0.010 | equals Ta1 to 1e-8 at seeds 1 to 3 | about the df formula, 0.051 (+- 0.005) | within +0.005 of the oracle |

(a1) is not expected to fix the leak: the null rate at `none` stays about 0.064 (L1) and 0.082 (M1).

## Lifecycle predictions (stage 2 lifecycle, seeds 1 to 3; K303_CHECKS=1)

L-1 (T0 on S, O, N equals KIT-210's committed rows exactly at `none` and `vd10`), L-2, L-2u, L-3, L-3b, L-5, L-6, L-8 (Ta1 on S
equals Tb on N to 1e-8 at `none` in P0, P2, L2, M2, L1, M1) pass; L-4 passes where a replicate has a feature with d - k < 1 at
`vd25` and is "not exercised" (reported, not a failure of the instrument) otherwise; L-9 (`quad-k303.R`) reproduces the five
moderated values to 0.001; every unit completes with `da_errors` 0 except that Tb may refuse on some replicates (reported with
its class). L-7 (the scorer's reduced reading) belongs to the scorer proof, a separate request after the scorer is written.
Limpa lifecycle (run 1 of C0, C2 and S1, 3 runs each, four workers): L-L1 (T0 with the sweep's k and controls equals the
package's correction-mode call, driven through the store, to 1e-8), L-L2, L-L3, L-L4 pass; the first send may need
instrument repairs (VAL-54, at most 3). An outcome not listed here is unpredicted: stop and hand back.
