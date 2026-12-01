# KIT-306 predictions (committed before any run; VAL-498)

Test file: tests/testthat/test-kit306-limpa-ruv-failed-stops.R (9 tests, 35 expectations).

## New file, base tree plus the file (branch kit-306-basetest) versus head (branch kit-306)

Head: 35 passed, 0 failed.

Base: 17 passed, 18 failed, all by value (the marker is absent, the status stays "complete", the analysis runs):

| Test | Fails on base | Passes on base |
|---|---|---|
| T1 failed request | marker TRUE, status pending, DE disabled, sentence once, notice text (5) | summary holds the error text, notice type error (2) |
| T2 correlation step | status pending, DE disabled, "Ready" removed, summary sentence, notice text, notice type (6) | correlation flag TRUE (1) |
| T3 DA | analysis not run, error notice (2) | guard: runs without the marker (1) |
| T4 explicit Skip | marker TRUE after the failure (1) | marker FALSE, status complete, DE pending (3) |
| T5 success after failure | marker TRUE after the failure (1) | marker FALSE, status, DE (3) |
| T6 guard, success first time | none | 2 |
| T7 guards (precondition, failure after delivery) | none | 4 |
| T8 managed failure | marker TRUE, status pending (2) | failed callback called (1) |
| T9 Reset | marker cleared (1) | none |

## Dependents (base v0.9-staging 0a17e2d52 versus head)

Verdict `same` for every file. Two files fail on both builds with identical counts in the KIT-305 record
(test-prot-norm-core.R, test-omic-norm-module.R); they are predicted unchanged. No difference predicted: no existing test
asserts the tab status after a failed RUV covariates request on DIA with limpa, and every changed read is guarded (marker absent
reads as FALSE). Browser and e2e lanes (Module CI) are not run.

## R CMD check

No new finding against base (3 warnings and 3 notes on both in the KIT-305 record).
