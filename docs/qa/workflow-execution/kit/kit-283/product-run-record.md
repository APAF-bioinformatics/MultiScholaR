# KIT-283 product change: run-tests run 46366700478 (request kit283-product-13373a61), read 2026-11-30

Package commit 13373a61, base f1c38eaef (staging code plus the new tests only). Jobs: tests success, check success. `compare.tsv` is copied as `product-run-compare.tsv`. **Verdict against the predictions: NOT as predicted; stopped and handed back (VAL-54), nothing fixed.**

| Prediction | Observed |
|---|---|
| 1. new file: base fails in every block, head 52 passed, 0 failed | base 10 passed, 10 failed, 8 errors (every block T1 to T10 fails or errors on base: failing-first holds); **head 51 passed, 1 failed: T10** (`expect_false(any(grepl("saved_entity\|P14\|cursor\|cohort", ...)))` matches "cursor" inside the word "precursor" in the plain sentences). A defect of the test's pattern, not of the product text; not corrected. |
| 2. registry file: base 1 failed, head 0 | **base 3 failed, head 2 failed**: the variants expectation is fixed by the change (3 to 2); the two remaining failures ("the registry carries the built-in operations ...", "unregistered or malformed operations ...": `integration_mofa_model` is registered but absent from the expected names) fail identically on base: they are on staging, not caused by this change. |
| 3. other files identical, none failing | identical on both sides (verdict `same`) for all 28, but five fail on both sides: `test-workflow-kit-harness.R` (1, a corpus hash), `test-workflow-checkpoint-harness.R` (1 error: package `lobstr` not installed), `test-workflow-omics-binding-steps.R` (2), `test-workflow-trx-declarations.R` (37). Not predicted; present on staging's code. |
| 4. R CMD check identical | identical: 0 ERROR, 3 WARNING, 3 NOTE on both sides, nothing only on head |

Cost: jobs summed from the run: about 130 job-minutes = 8.7 core-hours (plan 10.1 expected, ceiling 15.1).
