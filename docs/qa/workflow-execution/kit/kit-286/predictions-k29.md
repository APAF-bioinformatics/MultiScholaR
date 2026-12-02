# KIT-286 K286-29 request: predictions, committed before the request

Base e8bc259a5 (KIT-286 code with the old mapping plus the new T7 expectations); head = the commit carrying this file
(the fix of 6ae00a9a plus docs only). Files and expected verdicts:

| file | base | head | verdict |
|---|---|---|---|
| test-kit286-dia-size-ceiling.R | failed: the T7 block fails on the new expectation (the detail of a non-group limit still says "protein groups"); every other block as in run 46382359134 head (all pass) | ok: 61 passed + the new expectations, 0 failed, 0 errors, 0 skipped | fixed |
| test-prot-annotation-uniprot-empty.R | 327 passed | 327 passed | same |

Budget: expected 1.2 core-hours (two test jobs of about 12 minutes, plan and results), ceiling 2.0. An unpredicted verdict
= stop and hand back (no fix, no re-send).
