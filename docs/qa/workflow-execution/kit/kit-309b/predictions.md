# KIT-309b predictions (pre-tag items R-01, R-03, R-04 of AUDIT-KIT-309 section 5), committed before the run

Base: staging 0b2f824c (kit-309 merged). Ceiling 6 core-hours. Branch kit-309b from staging 0b2f824c.

Change: test-kit204 gains the saved-results-path test (`counts$not_tested_ruv`, the two-line text); `omicDaSummaryText` matches the RUV ids with their assay and no longer evaluates `selectedAssay %in% names(...)` (a NULL assay does not stop); a kit309 test for both; NEWS names proteomics in the split sentence and scopes the manual-k sentence to proteomics (draft markers stay).

Predictions (head against base = staging + the two changed test files, branch kit-309b-basetest):
- test-kit204: head all pass (81 + the new test); base fails by value in the new test (no `not_tested_ruv`, one line only).
- test-kit309-lipid-metab-app-route: head all pass; base (new test file on staging code) fails by value in the R-03 test (L1 of `neg` counted on line 2 with All assays); the NULL-assay expectation errors on base only if ids exist (yes: it errors).
- test-kit196, test-kit308, test-omic-da-module (1254/115 both sides), test-workflow-dia-products, test-workflow-saved-da, test-kit280, test-workflow-memory-mechanism-member, test-kit220 (71/2 both sides: trx corpus hash), test-kit172: same.
- R CMD check: 0 errors, 3 warnings, 3 notes on both sides, identical findings.
