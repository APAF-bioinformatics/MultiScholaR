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

## Observed in the first pass (AUDIT-KIT-306 F06 a, b)

- The stop rule fired: `test-omic-norm-ruv-design.R:906` asserted the refused request's notice exactly and moved (1153/0 base, 1152/1 head); it was not predicted ("No difference predicted" above). The one correction pass was used on the expectation (e52c5510). The expectation now also pins draft wording.
- `test-omic-norm-module.R` was named above as a dependent failing on both builds; it was not in the request. `test-workflow-operation-registry.R` (1107 passed, 2 failed on both) was not predicted and is unchanged.

## Repair pass, rows added to the new file (AUDIT-KIT-306 F01 to F04; written before any run)

T10 and T11 (F01 guards: a failure after the RUV state is committed, in process and managed, is not a failed request), T12 (a failure cleared by a later delivered result whose combined figure fails), T13 (F03 input refusals mark), T14 (F02 export refused, guard exports), T15 (restore clears the marker). 53 expectations in total (35 + 18).

Head: 53 passed, 0 failed.

Base tree plus file: 27 passed, 26 failed (the 18 above, plus T12 1, T13 3, T14 3, T15 1, all by value; T10, T11, the T14 guard and the T15 clear pass on base because base never sets the marker).

Dependents, check: as in the first pass, plus the seven files of F07 and the four Summary files; predicted `same` (no existing test produces a failed RUV covariates request with a RUV head or exports under a marker). Summary rows and the marker rename (C1 to C3) follow KIT-305's merge.

## Second repair pass, after KIT-305's merge (VAL-503, VAL-504, VAL-505; written before any run)

Merged origin/v0.9-staging (KIT-305 included) into kit-306; the marker is renamed `ruv_run_failed` (C2); the proteomics Summary guard reads it above the head rule (C1) with a proteomics text (C3, draft); both NEWS entries kept (C4). Rows added: T16 (the guard refuses with the text and passes without the marker), T17 (a failed press, then the guard refuses; the explicit Skip lifts it). New file: 58 expectations.

Head: 58 passed, 0 failed.

Base (current staging plus the file): 29 passed, 29 failed, by value: the 26 of the first repair pass, T16 2 (class, text), T17 1 (class). T10, T11, the T14 guard, T15's clear, T16's first expectation and T17's last pass on base.

Dependents (base = staging tip, head = kit-306): the 29 files of the first pass, the 7 files of F07 (`test-kit225-prot-norm-reset-source`, `test-kit252-managed-failure-text`, `test-kit257-norm-own-files`, `test-omic-da-module`, `test-omic-enrich-module`, `test-omic-norm-module`, `test-workflow-kit-harness`) and `test-omic-summary-module`, `test-workflow-integration-input` (the other two Summary files are in the 29): 38 files. Predicted `same` for every file; `test-prot-norm-core` (379 failed), `test-workflow-operation-registry` (2) and `test-omic-norm-module` (58) fail on both builds. R CMD check: no new finding. One Module CI on the final head runs to completion as a recorded deviation. Ceiling 50 core-hours.
