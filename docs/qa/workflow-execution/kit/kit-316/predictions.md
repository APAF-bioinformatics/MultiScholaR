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

## E3. D7 and D8, statistics file (committed before the request that carries them)

Seven tests are added to the same file (32 in all): five named "T7 D7" and two named "T8 D8".

| Side | Prediction | Mechanism |
|---|---|---|
| base | all seven fail with an error | each calls a function base does not define (`ruvDiagD7Fits`, `ruvDiagD7`, `ruvDiagOverlapReference`, `ruvDiagD8`, `ruvDiagD8Kernel`) |
| head | all seven pass, none skipped | |

Not predicted with confidence (never run; the laptop runs no R):
- "T8 D8: held-out controls differ ... before and not after": the counts are asserted against `stats::lm` on the same split, which holds whatever the values are; the three plain inequalities (share before at least 0.6, share after at most 0.2, median absolute difference after below a quarter of before) rest on the fixture's construction (one unwanted factor with a group difference of 2 and a within-group standard deviation of 0.5, noise 0.1, 30 controls per half). If one of them fails with the counts equal to the hand computation, the fixture is weaker than designed, and that is a fixture correction, not a change of D8.
- "T7 D7: the overlap ... is exact": the value `sqrt(1.5)` for `limma::contrasts.fit` is the ticket's and was checked by hand for the orthogonal branch of `contrasts.fit`; a limma that takes another branch on this fixture would fail that line only.

A finding made while writing D7 (reported, no prediction rests on it): `limma::contrasts.fit` and `ruvExactContrastsFit` keep a comparison for a feature whose own samples alias a factor with it, because `lm.fit` drops the aliased column for that feature and the comparison's weight on it is 0. D7 therefore counts "can no longer be compared" from its own check of each pattern of measured samples (`ruvDiagEstimable`), and takes every number from the two limma fits as the ticket states.

## E4. The product, the record section, the sentences, the plots and the section (committed before the request)

New file `tests/testthat/test-kit316-ruv-diagnostics-panel.R`, 8 tests; base is `kit-316-base-file` (91d97960 plus only the two test files).

| Side | Prediction | Mechanism |
|---|---|---|
| base | all 8 tests fail | 7 call a function base does not define (`buildRuvDiagnosticsProduct`, `ruvDiagnosticSentences`, `omicNormRuvDiagnosticsSection`) and error; "T9" first fails its count of `diag_` templates (base has none), then errors |
| head | all 8 pass, none skipped | |

Not predicted with confidence (never run):
- "T14 the section ...": the alternative text is read from `shiny::testServer`'s plot output, which draws the plot on the runner's graphics device. A failure to open a device there is an instrument matter of that expectation, not of the alternative text.
- "T9 ... a sentence changes only in its numbers": rests on both fixtures having the same statuses in every diagnostic (the count of patterns is set by hand for that reason) and on the controls' median shift having the same sign in both.
- "T14 every sentence is a template": the third D5 sentence names A as the group in which the controls are lower (20 of the 60 controls are shifted up in B); a fixture whose median shift is not positive fails that line only.
