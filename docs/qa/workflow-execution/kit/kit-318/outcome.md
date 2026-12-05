# KIT-318 outcome: code and tests (sections 3 to 5)

Branch `kit-318` cut from `origin/kit-314` (001e3a5ec). Section 6 (the simulator check) is not part of this outcome.

## Change

- `R/utils_workflow_analysis_record.R`: marker row `trx_ruv_estimation_counts` (option `MultiScholaR.trx_ruv_estimation`, current `upper_quartile`, earlier `raw`).
- `R/utils_workflow_trx_declarations.R` (`trxRuvsOperation`): the marker is in the `trx_ruvs` declaration's `fixed`, declared designs included; the legacy branch (automatic and manual, one call site) runs `trxRuvFactors(..., "RUVs")` plus `control_source` from the grid when the marker is current, `trxRuvs` otherwise.
- `R/func_trx_ruv.R`: `trxRuvEstimationCurrent()`; one doc line on `trxUpperQuartileCounts`.
- No outcome field, no new warning, DE model and declared designs untouched. NEWS draft under the unreleased heading (owner wording).
- `W_` columns (F13): the legacy step starts from the previous run's start (KIT-194 run rule), so a W-carrying source was not found on that path; `trxRuvFactors` drops `W_` from its own design. No state-side drop added on the legacy branch. Not established beyond reading the run rule.
- Refusals of section 4 are now raised on the legacy path (T3 covers residual limit, upper quartile 0, step-level no commit). The ones from `trx_ruv_k_unavailable` after RUVSeq and identical runs are not fixtured.

## Tests

New file `tests/testthat/test-kit318-trx-legacy-estimation.R` (T1 to T8). Deviation from T4 (F18): the old record is made on head under the earlier option (marker omitted by `workflowFixedInForce`), not on a base build, because the runner compares per job; the earlier rule's W is checked against `trxRuvs` computed in the test, and the replay states and fingerprints must match. The DE table itself is not replayed in T4 (the DE kernel is untouched); the replay compares states. T6 managed path covers the legacy step only; the declared design is in process only.
`test-workflow-trx-declarations.R`: four notebook-parity tests run under `MultiScholaR.trx_ruv_estimation = "raw"` (F07).

## Runs (GitHub runners, env MULTISCHOLAR_TRX_MANIFEST_NOTE=1)

- 47491167363 (pair): new file base+file 8e9622b1: 87 passed, 9 failed, 2 errors; head a2fa962a: 113 passed, 0 failed (fixed). The guard T4 passes on base. `test-workflow-trx-declarations.R`: 313 / 31 failed on base and head, same messages (the failures are stored KIT-040 pins already failing on base).
- 47492451247 (52 dependents plus R CMD check, base 001e3a5e): 46 same, 6 message-changed, 0 new failures. Check: 0 errors, 3 warnings, 3 notes, identical on both sides.

Moved tests (all failed on base already, stored oracles; all predicted by the class "values that pin legacy W or DE move"; the ticket does not list them by name): `test-gui-entry-transcriptomics.R` KIT-101 lane trx_screen (DE counts up 8 to 9, down 15 to 17, state hashes); `test-module-ci-trx-da.R` MCI-031.1 (FDR column hash); `test-omic-da-module.R` trx_refusals, trx_main, trx_managed; `test-omics-summary-core.R` trx_main, trx_managed; `test-omic-summary-module.R` trx_main, trx_technical, trx_managed; `test-trx-norm-module.R` four tests (state hashes). Predicted record-level moves (the new marker row in pinned `trx_ruvs` parameters) did not occur in any dependent. Unpredicted: none.

## Spend

3.14 core-h (pair) plus 36.08 core-h (dependents and check) = 39.22 core-h against the 30 core-h engineering ceiling: **exceeded by 9.22** (52 files and the check on both sides in one request; the check ceiling of 40 is separate). No further run was sent.
