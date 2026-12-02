# KIT-286 M-02 (b): KIT-301 on the DIA RUV step, one observable on the merged head: predictions, committed before the request

Merged head: kit-286 after the second staging merge (staging 2e9b333b, KIT-301 merged). KIT-301's delta on the R paths (`git diff 8e563ccf 2e9b333b -- R src DESCRIPTION
NAMESPACE inst tools packaging`): new `R/func_general_ruviiic_nipals.R`; `R/func_prot_s4_norm_methods.R` (the protein `ruvIII_C_Varying` now calls the R-level NIPALS-fill path
`ruvIIICCorrect` when `ruvIIICNeedsFill(Y, k)` is TRUE, otherwise the compiled `RUVIII_C_Varying` as before); `R/func_pept_s4_norm_methods.R`, `R/func_lipid_s4_ruv_methods.R`,
`R/func_metab_s4_ruv_methods.R` (other omics); DESCRIPTION (1 line); test `test-kit301-ruv-missing-fill.R`. On KIT-286's chains only the default-RUV DIA `normalization-ruv`
step (step 13) can reach the changed branch; DIA_LIMPA's covariates step and the skip-mode chains cannot.
Reading (AUDIT-KIT-286-merge-20261202, M-02): the dispatch is a pure function of the table; the simulated stores give a complete protein table at step 13, so the compiled
routine runs as before. The coordinator ruled (b): observe it.

Request, one: the V4 DIA chain, in process, default RUV, from the Q-value step to and including `normalization-ruv` (`stop_after=normalization-ruv`), on the merged head
(series mcr in driver.R; the rows of J1's V4 chain without the later steps). Compared with J1's V4 DIA record (`j1/chain-steps.tsv`): the step-13 `page_hash_sha256` and
`counts_sha256`, and the steps 1 to 13 hashes. Records the RUV step's seconds (J1: 509 s on EPYC 9V74; mc1 on the 7763: 733 s).

Declared: expected about 40 job-minutes (the chain to step 13 about 22 minutes at the 7763's speed, store generation, install, set-up); ceiling 4 core-hours (60 job-minutes);
script timeout 50 minutes. A new runs.tsv line. A mechanics failure with no result may be re-sent at most three times (VAL-54).

Prediction: all 13 steps complete; every hash of steps 1 to 13 equals J1's, in particular step 13's `page_hash_sha256`; the RUV step takes about the 7763's earlier figure
(733 s, J3 managed 777 s), within the CPU spread of -17 to +10 percent. Decision: a step-13 hash that differs from J1's means the compiled routine did not run (the fill path
was taken) and is a product finding: stop and report. A time beyond 900 s on the RUV step is reported (the 900 s rule covers the steps to the rollup, not this step).
