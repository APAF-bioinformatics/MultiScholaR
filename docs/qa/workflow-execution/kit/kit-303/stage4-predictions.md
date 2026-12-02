# KIT-303 stage 4 predictions (committed before the implementation commit and before any send)

Branch `kit-303-impl`, from `origin/v0.9-staging` `d1839a3bb` (KIT-301 is NOT merged on staging, so the new function for missing values does not exist; the
legacy lipid/metab methods already record `args$ruv_number_k` and `args$ruv_grouping_variable`, proteomics records both under `args$ruvIII_C_Varying`, so no
record is added by this change). Decisions in force: VAL-499 (a1 for the legacy route), VAL-500 (no adjustment for technical-replicate designs, with a log note),
VAL-501 (limpa correction mode: (a1) plus a steering warning), VAL-492 (the classed refusal `ruv_legacy_formula_outside_replicate_sets`), VAL-490 (runs removed
after RUV: df - k with a recorded note). OQ-5 (the per-omic wording of the refusal) is open with the owner: the per-omic message is the recommended form.

## What is predicted

1. **The new file `test-kit303-legacy-da-adjustment.R` (11 tests: a1 value tests, e1 to e4, the lipidomics S4 route, the refusal).** On the base commit every test fails or errors
   (`ruvAdjustFitForRemovedFactors`, `ruvDaAdjustmentStatus`, `ruvRecordedK` and the argument `ruv_removed_k` do not exist; the lipidomics integration test finds no
   `ruv_df_adjustment`). On the head every test passes. A test that passes on base is not accepted.
2. **Complete-data and no-RUV behaviour unchanged.** With no RUV step recorded (`k = 0`) every route calls its code exactly as before: `ruv_removed_k = 0L` returns the fit untouched,
   the base-fit identity string is unchanged (`accepted-ruv-component`), the result identity is unchanged. The dependents run (every test file that names a DA function or a RUV
   record, 70 files, one process per file) therefore has the same outcome on base and head for every file that does not run the legacy DA after a recorded RUV step.
3. **Files expected to move (stored values on the legacy route after a RUV-III-C step with k >= 1):** to be read from the base-against-head comparison; candidates
   `test-kit129-run-path.R`, `test-workflow-lipid-declarations.R`, `test-workflow-metab-declarations.R`, `test-workflow-saved-da.R`, `test-omic-da-module.R`, `test-kit221-da-several-comparisons.R`,
   `test-kit255-omics-correlation-assays.R`, `test-kit280-prot-threshold-values.R`, `test-prot-07d-da-model-stats-shared.R`. A moved stored value not explained by the
   adjustment, or a file that passes on base and fails on head for another reason, stops the ticket (no loosening). Stored references are not edited here (VAL-410: re-record at the end).
4. **R CMD check:** no new note, warning or error against base (the three exported functions gain one documented argument, `ruv_removed_k`; the man pages are edited to match, since no R may run locally).
5. **Cost:** targeted file 2 x about 12 job-minutes; dependents and check about 30 core-hours; ceiling 40 for stage 4.
