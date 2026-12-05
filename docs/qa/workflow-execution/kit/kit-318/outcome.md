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

## Section 6 instrument: lifecycle and pilot (not decision runs)

Script and predictions committed at 21c5e5ec, before any request. Booked to the separate 40 core-hour check budget (engineering ceiling now 45, VAL-613; the section 3-5 spend of 39.22 core-h is inside it).

- Lifecycle 47496608847: passed as predicted (see runs.tsv): the script observed one run per cell to completion and a planted failure (B crashed, H refused with `trx_ruv_k_unavailable`) with events and tables written.
- Pilot 47497831242 (a), 47497833680 (b), 47497836119 (c), 47497838698 (d): 20 runs per cell, seeds 9001-9020; every run completed in both arms. Readings below judge nothing (n = 20; 95 percent intervals are paired t, Clopper-Pearson for shares).

| cell | mean FDP B / H | mean TPR B / H | paired FDP diff (95% t) | paired TPR diff (95% t) | other |
|---|---|---|---|---|---|
| a | 0.0491 / 0.0488 | 0.720 / 0.742 | -0.0003 (-0.0045, +0.0040) | +0.0214 (-0.0153, +0.0582) | P1 share 0.90 (0.68, 0.99); median abs r_H 0.32 (B 0.40) |
| b | 0.0499 / 0.0486 | 0.770 / 0.758 | -0.0013 (-0.0044, +0.0018) | -0.0115 (-0.0186, -0.0044) | |
| c | any-call share 0.05 / 0.15 | | | | paired diff +0.10 (-0.11, +0.31); one run with a call under B, three under H |
| d | 0.2734 / 0.2576 | 0.679 / 0.711 | -0.0159 (-0.0336, +0.0018) | +0.0324 (+0.0044, +0.0604) | P1 share 0.90 (0.68, 0.99); median abs r_H 0.29 (B 0.46) |

Observations to carry into the decision runs (no action taken, nothing re-thresholded): in cell (b) the pilot's paired TPR difference (-0.0115) is beyond the 0.01 guard margin and in (c) the any-call difference (+0.10, two calls more in 20 runs) is beyond +0.01; at n = 20 both are inside their intervals' noise, and the margins are fixed. In (a) and (d) the P1 share sits at the bound 0.9 and the median abs r_H is under 0.5.

## Projection for the 500-run decision runs (2,000 runs)

From the pilot: 36 to 44 s wall per cell for 20 runs on 4 cores, about 8.3 core-seconds per run, so 2,000 runs are about 4.6 core-h of compute. Each job also spends about 11.7 min in library setup (scripts job 12.45 min of which the script ran 58 s). Billed as job minutes x 4 / 60:
- 4 jobs (one per cell, 500 runs on 4 cores, about 18 min of script): about 30 min each, 8.0 core-h, plus 10 percent = 8.8 core-h.
- 8 jobs (250 runs each, about 9 min): about 21 min each, 11.2 core-h, plus 10 percent = 12.3 core-h.
Either fits the 40 core-hour check budget (4.47 used so far; total with the wide option about 17). Not sent; the decision runs wait for KIT-314 to land and the coordinator's word.
