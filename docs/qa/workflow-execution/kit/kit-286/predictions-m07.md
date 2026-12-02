# KIT-286 follow-up M-07: the RUV step at the VAL-456 sizes with scattered missing values, on staging 8e36ce91: predictions, committed before any request

Question (coordinator, 2026-12-02): how long does the RUV step take, and how much memory, at the largest verified size, on the build users will get (staging 8e36ce91, which
carries KIT-301's fill branch (C7) and KIT-304 commit 1's default design `groups_all_features`), when the protein table has scattered missing values so that the fill branch is
taken? The 0.9.1 NEWS timing sentence (VAL-509: "about 13 minutes on the faster processor, 18-20 on the slower"; DIA's RUV "about 8.5 and 12-13") is for COMPLETE tables.

Build: branch `kit-286-m07` from origin/v0.9-staging 8e36ce91; the product code is not changed; the instrument (docs/qa/workflow-execution/kit/kit-286) gains the arms below.

Store (the V5a recipe: 12 runs, 40,000 protein groups, 6 peptides per group, 2 forms, DIA-NN style strings = 240,000 distinct peptides, 5.76 million precursor rows), made with
`gen-store.R missing=0.10`: 10 percent of the protein-run cells (480,000 cells) are removed, all the rows of one protein in one run. How the missing values are made: half of the
share is MCAR (probability 0.05 per cell), the rest is value-dependent: probability 0.10 x (1 - u), u the rank (0 to 1) of the cell's mean log2 Precursor.Quantity, so lower cells
are likelier; the mean over cells is 0.10 and the probability runs 0.05 to 0.15. Seeded (generator seed + 1). The realised share is in the store's receipt. 10 percent is the size of
the largest arms of KIT-210 (vd10, mcar10); the mechanism is this instrument's own (KIT-210's simulator is not used). The peptide imputation step is SKIPPED (the GUI's own
option; with it on, the removed cells are imputed back before the protein table exists), so the cells reach the RUV step; filters that remove proteins act as they do.
Companion store `V5aMDL`: the same table typed DIA_LIMPA.

Arms, four requests, in parallel jobs, in process, from the Q-value step to and including the RUV step; one chain each:
- m07a: DIA, `normalization-ruv` with `ruv_design = "groups_all_features"` (named explicitly), `ruv_k_rule = "num_sv_be"`, `ruv_k_seed` NULL (the default seed): the shipped default.
- m07b: DIA with limpa, `protein_ruv_covariates` with `ruv_control_rule = "all_features"`, `ruv_k_rule = "num_sv_be"` (the declared design's covariates form).
- m07c: DIA, today's automatic RUV (legacy: no `ruv_design`), the comparison.
- m07d: DIA with limpa, today's sweep covariates (legacy), the comparison.
Recorded per step: seconds, peak above baseline, the runner CPU model. In process only: the managed launch adds about 4 s per small step and was equal to in process on one CPU
(outcome-mc.md); the 1,800 s deadline is judged by the in-process seconds.

Judgement: the rule "every step to the rollup at most 900 s and 6 GiB above R's start" (VAL-456; it does not cover the RUV step, which the NEWS sentence states separately) and the
1,800 s per-step deadline of the managed worker; here read for every step including the RUV step. If any step exceeds a limit: stop and report (an owner item for the NEWS timing and the limits).

Declared: expected about 200 job-minutes in total (m07a 45, m07b 55, m07c 45, m07d 55), ceiling 20 core-hours = 300 job-minutes for the line (each request declared 75 job-minutes
at most); script timeouts 80, 95, 80, 95 minutes. Arms run on separate runners: the CPU models may differ between arms (stated per arm; time ratios across arms are read with it).
A mechanics failure with no result may be re-sent at most three times (VAL-54); a result is not re-run for being unfavourable.

Predictions (INFERRED from the complete-table records: DIA RUV 509 s on the 9V74, 733 to 777 s on the 7763; DIA_LIMPA covariates 763 s on the 9V74, 1,092 to 1,180 s on the 7763;
KIT-301's measurement of the fill path at 8,000 proteins x 256 runs: 5.5 minutes against 2.6, about 2 times):
1. The stores build; the Q-value step to the protein rollup keep their recorded sizes and times within the CPU spread; about 10 percent fewer protein-run values at the rollup; the
   proteins removed by the replicate and intensity filters are a few percent more than on the complete store.
2. m07c (legacy, fill branch taken): the RUV step takes 1.2 to 2.5 times the complete-table figure of its CPU: about 600 to 1,300 s; peak 0.4 to 1.0 GiB (complete: 0.35 GiB).
3. m07a (the default design): about the same as m07c (the factors from `num_sv_be` add the sva count and the corrected matrix goes through the same routine): 600 to 1,500 s; peak 0.4 to 1.5 GiB.
   The chance that a step exceeds 900 s in process on a 7763: about 40 percent for the RUV step (it already took 733 to 750 s complete); no step to the rollup exceeds it.
4. m07b and m07d (DIA with limpa): the quantification fills the matrix (the DPC step), so the covariates step sees a complete table and takes its complete-table time:
   about 760 to 1,200 s depending on the CPU, peak about 0.5 GiB; the declared design's control rule `all_features` skips the sweep, so m07b is expected faster than m07d (perhaps 0.2 to 0.7 times).
   The steps before the covariates step (the DPC quantification at 40,000 groups) take their complete-table seconds (about 190 to 390 s).
5. No step exceeds 6 GiB. Whether the RUV step exceeds 900 s in process is the item that could change the NEWS timing and the limits; if it does, that is reported, not repaired.
