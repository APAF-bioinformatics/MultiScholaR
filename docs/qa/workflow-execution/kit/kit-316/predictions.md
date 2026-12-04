# KIT-316 predictions

This file holds the engineering predictions (what each test request is expected to show). The validation predictions of ticket section 5 (cells, seeds, marks, the three derivations, the evidence table) are **not frozen here yet**: ticket 5.1 allows that only after the cell and seed tables of KIT-313 and KIT-314 are committed on their branches, and KIT-314 has committed none (inventory, top table). No simulator or public request is sent before they are added to this file in a commit of their own.

## E1. Sequence A, statistics file (committed before the request `kit316-a-newfile-1`)

Request: `tests/testthat/test-kit316-ruv-diagnostics.R`, base `kit-316-base-file` (91d97960 plus only that file) against the head.

| Side | Prediction | Mechanism |
|---|---|---|
| base | the test named "T4 guard" passes; every other test fails with an error | every other test calls a function that base does not define (`ruvDiagnosticScale`, `formatRuvDiagnosticNumber`, `ruvDiagArrangementCounts`, `ruvDiagLabelLevel`, `ruvDiagD1` to `ruvDiagD5`, `ruvDiagTermShare`, `computeRuvDiagnostics`, `ruvDiagWithDeadline`); the guard calls only `estimateRuvFactorCount`, `permuteRuvResidualShares` and `sva::num.sv` without the new argument |
| head | all 25 tests pass, none skipped (`sva`, `ruv` and `edgeR` are installed on the runner) | |

Not predicted with confidence, and what follows if it fails on head: "T4 D3: the previewed overlap is that of the RUV-III kernel's factors" holds the ticket's 3.1 derivation against `computeOmicsRuvAssayFactors` at 1e-8. It was derived by hand and by the plan audit, never run. A failure there is a result about the derivation's scope, reported to the coordinator, and not repaired by loosening the tolerance.

## E2. Dependents of the statistics change (committed before the request)

The only edit of existing code in sequence A's statistics is the optional argument `additional_term` of `estimateRuvFactorCount` and the helper `ruvFactorCountModel` it now calls for the removed model. Prediction: every dependent that calls the estimate is `same` on base and head (`test-ruv-factor-count.R`, `test-kit127-omics-ruv-factors.R`, `test-trx-ruv-designs.R`, `test-prot-ruv-factors-in-model.R`, `test-dia-limpa-ruv-rules.R`, `test-omic-norm-ruv-design.R`), because with the argument NULL the model matrix is built by the same expression and the returned list has the same fields and values.
