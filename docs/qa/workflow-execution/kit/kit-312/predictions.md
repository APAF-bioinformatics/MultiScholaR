# KIT-312 predictions

Runs k312-a-failfirst-base and k312-a-dependents-1 were sent WITHOUT committed predictions (recorded here as a deviation).

## k312-b-failfirst-1 (base+file against head e267d824)
- test-kit312-supplied-controls-qc-exempt.R: head all pass; base fails (unused argument / missing variants / no removal / no consistency refusal), verdict fixed.
- test-dia-limpa-ruv-rules.R: head all pass except failures present on base; base fails the modified supplied-list DA expectation and the new KIT-312 limpa test.

## k312-b-dependents-2 (base 1043dd58 against head e267d824)
- Predicted dependent changes (existing tests updated, reasons in outcome.md): test-kit129-run-path.R, test-trx-ruv-designs.R, test-metab-qc-shared.R, test-dia-limpa-ruv-rules.R: head passes where base passes; counts equal except the added KIT-312 tests.
- test-workflow-omics-binding-steps.R: stale snapshot, fails on base and head alike; head differs by one added recorded parameter (protected_features).
- All other files: same.

## Amendment (2026-12-04, after reading 47263436942, 47275648783, 47275645352, 47244248937)
Not re-predicted; recorded as pre-existing (same failing tests on base and head): test-prot-norm-core.R (14 stored-reference tests), test-workflow-saved-da.R (6), test-trx-ruv-designs.R (6 manifest-digest), test-kit129-run-path.R (10 manifest-digest: transcriptomics corpus manifest), test-trx-kernels.R, test-trx-publication.R, test-workflow-trx-declarations.R, test-integration-input-transcriptomics.R, test-kit274, test-kit220, test-kit224, test-module-ci-trx-qc.R, test-trx-da-without-ruv.R, test-prot-ruv-factors-in-model.R, test-workflow-omics-binding-steps.R, the M29 digest test of test-dia-limpa-ruv-rules.R; missing packages (lobstr, shinytest2) in test-workflow-gui-diagnostic.R and test-workflow-saved-exports.R; test-workflow-operation-registry.R (an operation name "DA-contrast-output" present on both sides, not from KIT-312).
Departures caused by KIT-312, corrected in the correction pass: (a) the replay marker row ruv_supplied_controls in the RUV covariates record (test-workflow-prot-declarations.R expectation updated); (b) classic proteomics supplied-list tests of test-kit129-run-path.R compared against a reference that kept the controls, and one call without the filters' list (updated); (c) limpa value lacked ruv_controls_removed (a misplaced parenthesis in the value's c(); fixed).
Fail-first note: a request whose base already holds the test file runs that file as it is on base; the proteomics tests of 47275648783 did not exist there (65 against 172 expectations), so fail-first of the proteomics tests is shown by a base without the file (k312-prot-failfirst-2, base 1043dd58).
