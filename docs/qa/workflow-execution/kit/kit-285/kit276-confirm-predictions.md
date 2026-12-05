# KIT-285: confirming request for the kit276 T8f fix (predictions, before the send)
Head only (package commit = the commit holding this file, after the fix 86d0aaac): `test-kit276-ruv-superseded.R` whole file once and `test-workflow-figure-paths.R`, plus `packaging/verify/repeat-kit276.R` (T8f alone, 4 repeats).
Predictions: kit276 file 229 passed 0 failed (base's count; the fix adds one expectation per T8f run, so 230/0 is possible: `expect_lte(length(fresh), 1L)`); figure-paths 185/0; all 4 T8f repeats pass (12 passed there, 13 with the added expectation) whether or not the two archives share a second; the printed names are as before.
Cost: expected 3.3 core-hours (a shard job and a script job, each with its install), ceiling 5; checkpoint total 79.4 so far, ceiling 90.
