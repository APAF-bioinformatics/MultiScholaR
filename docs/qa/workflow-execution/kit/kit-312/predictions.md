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

## KIT-312 section 6 probe (committed before any probe request; 2026-12-04)
Mechanism checked: the 23 ratio-1 ERCC identifiers of the pinned ExFold table (class `null` for the A-B contrast, the KIT-295 rule) are given as the supplied list to the six SEQC site imports (sites AGR, BGI, CNL, COH, MAY, NVS; the import state is the design step's object, technical replicates summed per library as the app does), passed to the protected expression filter and then to the RUV design step `supplied_controls`. Not a counted run and not a KIT-295 result.

Per site, four counts are recorded: present at import (list identifier, resolved one-to-one and case-insensitively to the data's exact identifier as KIT-295 did, found among the import's features), constant or all-zero at import (across the summed import columns), kept by exemption (listed controls kept by the protected filter that the unprotected filter removes), reaching RUV (`ruv_control_count` of the RUV step's outcomes).

**Exact prediction, per site:** reaching RUV = present at import minus constant at import. Both terms are computed independently of the package, from the import counts (a base-R row sum per technical-replicate set and a max-equals-min test), before the package is called. Kept by exemption is predicted as (present minus constant) minus the number of those controls the unprotected filter already keeps.
**Base (no exemption):** the controls reaching RUV equal the post-filter count, 18/16/17/16/18/18 per VAL-546 (the sites in the order AGR, BGI, CNL, COH, MAY, NVS as listed in the KIT-163 preparation); the probe also computes the unprotected filter's count per site as a cross-check and records it.

**Terminal outcomes (declared before the run):**
- prediction met at every site (observed ruv_control_count = predicted at all six) = pass.
- a valid count that differs from the prediction at any site = an unfavourable valid result: preserved as it is, not retried, and read by the coordinator.
- an instrument failure (a script or fetch mechanics failure with no result for a site, `status` other than `completed`, or the run red without the six rows) = the VAL-54 re-send rule (four conditions, at most three), not a result.

**Lifecycle test (own request first, synthetic fixture, no network):** the fixture plants 23 identifiers: 5 absent from the table, 3 all-zero, 2 constant, 13 present with low non-constant counts (2 spelled in lower case); expected per fixture site: present 18, constant 5, predicted reach 13, kept by the unprotected filter 0, kept by exemption 13, observed ruv_control_count 13, verdict met. Forced failures: (a) a fractional count in one site (stage `import` refused), (b) a site holding none of the listed features (stage `ruv` refused, fewer than 2 controls). Each failed site must still write its row (status failed, failed stage, error class, the independently computed counts), the other site must complete, the progress table must show the stages of every site through to its record, and the exit status of the driver must be 1 when any site failed and 0 otherwise.

**Core-hour ceiling:** the cap of 40 core-hours for the probe and its lifecycle together. Per-step minutes of the SEQC cells are not recorded (AUDIT-KIT-296-299 section 2.4 gives per-run minutes only), so the ceiling is not derived lower. Actual spend is expected to be well under 10 (one fetch of the seqc tarball, six single-site journeys of a few steps); per-script timeouts of 30 minutes (lifecycle) and 90 minutes (probe), core-hours counted as job minutes x 4 / 60.
