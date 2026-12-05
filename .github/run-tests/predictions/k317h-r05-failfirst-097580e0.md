# KIT-317 r0.5 re-pin, fail-first run on 097580e02 (tests only, f2f5a757c code): predictions written before the run
Package commit 097580e02b8a11d731ebf1b2eee9aac458c4e612 = f2f5a757c plus the three new test_that blocks (H-02, H-01, H-03) and no fix.
Expected: harness-tests.tsv 67 tests; exactly 3 fail, the three new ones.
- H-02: fails (a) abort text and (b) lipid/metab notice read NA instead of ruv_factors_follow_groups; (c) the warning reads NA and passes.
- H-01: fails; ten transcriptomics legacy baseline pairs in map b still carry call_counts.
- H-03: fails; no l0-quartet-batch-refusal row in l0-cells.tsv.
All 64 earlier tests pass (as in run 47521464343). Verdict: failed as expected, 3 failed tests.
Projection: one job, about 14 min = 0.93 core-h (as 47521464343, 840 s); ceiling 6 core-h.
