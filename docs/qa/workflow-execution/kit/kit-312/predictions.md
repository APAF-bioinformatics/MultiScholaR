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

## k312-merged-dependents-1 (base origin/v0.9-staging 2d31cd496, whose R/ and tests/ equal 1043dd58, against the merged kit-312 head named in the request)
One dependents request over 136 test files: every file any KIT-312 branch touched, test-kit247-design-resave.R (file timeout 60 minutes; its lane drivers moved unchanged into helper-kit247-lane.R), and every test file that names a function the branches changed (grep of the filters and their S4 methods, the record, the RUV summary and texts, the QC modules and their compute functions), plus the earlier dependents lists. The head carries, beyond the earlier runs, the QC modules passing the design tab's list (`qcWithBusControls`) and the filters' note of the controls kept although they failed the rule (`qc_protected_kept` in the state's args, the record fields `protected_kept`, `protected_kept_sha256`, `kept_complete`, `kept_incomplete`, the RUV count `ruv_control_count_kept_by_exemption`, one row and one methods sentence).
- Same on both sides (no-list journeys; the note exists only for a run with a list): every file not named below, including the pre-existing failing set of the amendment above (same failing tests both sides).
- Only on head, all pass: test-kit312-supplied-controls-qc-exempt.R, test-kit312-gui-control-list.R, test-kit312-qc-modules-control-list.R (absent on base).
- Pass on both, counts equal: test-omic-design-module.R, test-prot-04b-design-server-shared.R, test-omic-norm-ruv-design.R, test-kit277-resave-carried-through.R, test-kit256-tech-rep-selection-cleared.R, test-prot-design-log2.R, test-module-ci-prot-peptide-qc.R, test-module-ci-prot-protein-qc.R, test-prot-02b/02c module tests, test-kit251-replicate-filter-one-click.R, test-perf107-audit.R, test-omic-qc-module.R (the modules pass an absent list as before: the request parameters are those of the base).
- Predicted to differ (stored gui-entry fixtures, accepted until VAL-410): test-gui-entry-proteomics.R, -lipidomics.R, -metabolomics.R, -transcriptomics.R, only where an oracle lists the design tab's outputs (extra `ruv_control_list_count`) or the normalisation tab's input and output ids; fixtures are not touched.
- test-kit247-design-resave.R: pass on both within 60 minutes (head 190/0 in 2644 s in run 47287142433; base timed out at its earlier ceiling of 2700 s while running).
- test-kit129-run-path.R, test-trx-ruv-designs.R, test-metab-qc-shared.R, test-dia-limpa-ruv-rules.R, test-workflow-prot-declarations.R: head passes where base passes; the failures present on both sides (manifest digests, the M29 digest) stay.
- A departure not listed here is a finding, read per expectation and not re-predicted.
