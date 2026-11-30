# KIT-286 J0: predictions, committed before the request

Purpose: the BASE control (ticket 6.3 V0 to V2, 6.4 criteria 1 and 3). Build under test: B = ff9938604e9255b3759df4760660a1eb501e45e4 on branch
run-k286-j0-base = the plain merge 6181a60b (staging 12f6b865 + kit-285 58780472) plus docs/qa/workflow-execution/kit/kit-286/ from
7e41acf2 and nothing else (the three checks: (a) diff of that directory to 7e41acf2 empty; (b) R/, src/, DESCRIPTION, NAMESPACE, inst/,
tools/ differ from 7e41acf2 exactly by kit-286's five R files reversed; (c) only that directory differs from the plain merge).
Series j0 (driver.R): direct rollups at V0, V1, V2 on both routes; the DIA chain in process (skip RUV, DA not published) at V0, V1, V2.
Budget: script timeout 75 minutes; ceiling 90 job-minutes (6.0 core-hours), inside the series ceiling of 700; expected 45 to 75
(INFERRED: two full chains at 960,000 precursor rows, about 17 fresh-process steps each, six rollup runs, three generations).
A result is a result (never re-run); an instrument fault = hand back with the diagnosis.

On the base, classes do not travel from the worker (K286-36) and `REFUSAL_TEXT` matches only kit-286's sentences, so a base refusal in a
chain is recorded `failed`, attribution `unattributed`. The direct rollups (measure.R) carry the class (`saved_entity_limit` is in
KIT286_REFUSAL_CLASSES, common.R).

| row | prediction |
|---|---|
| rollup V0 (5,000 groups), reference and native | `completed` on both routes; page hashes equal between the routes (`identical_to_partner` TRUE); summary and counts hashes recorded: the BEFORE-VALUES of criterion 1 |
| rollup V1 (10,000 groups, exactly the old limit) | the same: `completed` on both routes, hashes recorded; "more than 10,000" is the test, so exactly 10,000 passes (L1 `Protein.Ids` 10,000 is not above 10,000; the native lookup's `groups > 10000L` is not met) |
| rollup V2 (12,000 groups), reference route | `refused` (class saved_entity_limit): the accumulator's "summary dictionary exceeds limits" (12f6b865: R/func_prot_qc_filtering_progress_helpers.R:774-776, `Protein.Ids` above 10,000) |
| rollup V2, native route | `failed` (unclassed): `stop("annotation lookup exceeds key limit")` at L2 (R/utils_workflow_dia_relational_rollup.R, `readDIARelationalAnnotations`, groups above 10,000); criterion 3(b) as written |
| chain V0 (DIA, in process, skip RUV) | 15 steps `completed` through `da_stage`, every step `workflow_type` DIA, states equal the GUI table, tables observed and counts present where listed |
| chain V1 | the same as V0 (the Q-value step sees exactly 10,000 `Protein.Ids` and passes) |
| chain V2 | `failed` at step 1 (the Q-value step), no step 2: the worker's text is "summary dictionary exceeds limits" (the base `cli_abort` message of the same accumulator line), attribution `unattributed`, `head_unchanged` TRUE; no class is recorded in a chain |

Unestablished and named: whether the worker's text carries exactly that string or a prefixed form (the check is that it contains
"summary dictionary exceeds limits"; an exact difference is recorded, not a failure of the prediction); the V0/V1 chains' seconds,
peaks and store sizes are recorded, not predicted. On the base V0 and V1 stay under the 32 MiB dictionary bound (40,000 short
peptide strings, about 3 MB; INFERRED).
