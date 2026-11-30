# KIT-286 J2: predictions, committed before the request

Binding: kit-286 head cef0e4b1a6ecdc45ed3817e253ffb02c3c7bdff7 plus this file only (records and predictions after 7e41acf2). Series j2 (driver.R),
all in process, fresh process per step, `diag=0`: V4L DIA (40,000 groups, 12 runs, 4 peptides, Protein.Ids entries of about 40 characters; default
RUV, DA not published); V5 DIA and V5 DIA_LIMPA (40,000 groups, 12 runs, 12 peptides, DIA-NN-length strings, 11,520,000 precursor rows, 480,000
distinct peptides; default RUV; DIA_LIMPA on the limpa-typed copy V5DL); V5a DIA to IQ and V5a DIA_LIMPA to DPC (6 peptides, 240,000 distinct
peptides). V5c is NOT in J2. Declared: script timeout 225 minutes; ceiling 240 job-minutes (16.0 core-hours), the conservative re-cost of the
gate after J1; expected 172 (the split estimate). A result is a result; an instrument fault, or a gate error found by the auditor reading J1,
stops the series and is handed back.

Attribution comes before any constant moves (K286-28): the report states which limit refused (class and message) at which step; M moves only on
a peptide-caused failure; an envelope failure is repaired by the declared product change, never by lowering N or M.

| row | prediction |
|---|---|
| V4L DIA | the Q-value step's worker value is about 10 MB (the per-protein table twice, entries of about 40 characters; ticket 5.3 and the audit's table: 32 characters or more is 10.1 MB, 121 % of 8,388,608): the step ends `failed`, the text "execution handoff must be bounded immutable metadata", attribution `worker_envelope`, head unchanged, no step 2. By the ticket's declaration: if so, the repair is to stop returning the unused counts copy of the Q-value step (R/utils_workflow_dia_state.R:2974-2975) as a product change with its own failing-first test, NOT a lower N; the chain is not re-run in this series. If instead V4L completes, its worker value total is recorded and the declaration stays unused. |
| V5 DIA, Q-value step | passes narrowly: worker value total about 7.6 MB (90 % of 8,388,608; entries of 20 characters, `worker_value_total_bytes` recorded); a failure here is attributed `worker_envelope` and handled as the V4L row. |
| V5 DIA, remaining steps | 15 steps through `da_stage`, DIA-typed; peak above baseline below 6 GiB at every step (V4's maximum 1.24 GiB, scaled by 3: about 3.7 GiB); every step at most 900 s (criterion of 5.3). The default RUV `normalization-ruv` is about 509 s (it does not scale with rows). |
| V5 DIA_LIMPA | 10 steps through `da_stage`, DIA_LIMPA-typed; peak below 6 GiB. TIME: `peptide_accession_cleanup` is predicted to exceed 900 s (V4 334 s, times 3 for 3 times the rows, about 1,000 s); the covariates step about 763 s (not row-scaled). A step above 900 s is a finding against the time criterion for N (5.3): recorded, not retried; any speed change is a separate, measured item. |
| V5a DIA to IQ and V5a DIA_LIMPA to DPC | complete (8 and 5 steps); the M ladder rung of 240,000 distinct peptides: each step at most 900 s and peak below 6 GiB (V4's per-step seconds scaled by 1.5); the accumulator accepts 240,000 distinct peptides (limit 720,000). |
| Sizes (recorded) | the worker value total and largest element against 8,388,608 per step; the largest new entity file and store growth against 64 MiB; V5's group index rows against 25,165,824 (rows_out 11.52 M precursor, 5.76 M rolled). |
