# KIT-286 V4L repair: predictions, committed before the failing-first request

Declared in the ticket (K286-28, KIT-286.md:39): if V4L is refused by the result-size limit, the repair is to stop returning the unused copy of the
per-protein table, not to lower N. J2 (run 46459133573): V4L failed at the Q-value step on the 8 MiB bound.
Step 1 (this file): the failing-first run. Request: the new test file `tests/testthat/test-kit286-qvalue-result.R` alone, one shard, no check, on the
tests-only commit (R/ is the J1 to J3 binding's; only the test file is added). Declared ceiling: 15 job-minutes (1.0 core-hour); file timeout 20
minutes (expected a few minutes; 1.4 times is inside). Running ceiling: 557.7 spent + 15 = 572.7 of 700; ahead after the repair: the combined request (60)
and J4 (55): 687.7. The runner's CPU model is recorded.
Predictions on the tests-only commit: T1 FAILS by value: `counts` is a name of the Q-value value (the first expectation); T2 passes (the step commits
from a value with `counts` removed: the controller's finishing step reads the saved counts product, not `value$counts`). Anything else (an error building
the fixture, in the config read or the state save) is an instrument defect of the test, handed back with the diagnosis.
Step 2 (after the failing-first read): the repair, in its own commit: drop `counts = produced$counts` from the Q-value value (R/utils_workflow_dia_state.R:2982)
and a NEWS line. Instrument change declared now (before it): chain.R hashes a step's counts from the handoff's `counts` (chain.R, the record's
`counts_sha256` via `kitCountsHash(store, output, handoff$result$counts, ...)`). After the repair the Q-value handoff has no counts; the step-1 counts
are read from the saved counts product through the counts helper (common.R `kitCountsHash`, which resolves a saved reference by
`summarizeSavedDIAFiltering(scope, NULL, protein_column, <reference>)`), so V1's step-1 counts hash stays comparable with J0 and J1. Its own commit,
with a parse check; the Q-value step's value is otherwise unchanged (its `summary` is the same table, once).
