# KIT-312 predictions

Runs k312-a-failfirst-base and k312-a-dependents-1 were sent WITHOUT committed predictions (recorded here as a deviation).

## k312-b-failfirst-1 (base+file against head e267d824)
- test-kit312-supplied-controls-qc-exempt.R: head all pass; base fails (unused argument / missing variants / no removal / no consistency refusal), verdict fixed.
- test-dia-limpa-ruv-rules.R: head all pass except failures present on base; base fails the modified supplied-list DA expectation and the new KIT-312 limpa test.

## k312-b-dependents-2 (base 1043dd58 against head e267d824)
- Predicted dependent changes (existing tests updated, reasons in outcome.md): test-kit129-run-path.R, test-trx-ruv-designs.R, test-metab-qc-shared.R, test-dia-limpa-ruv-rules.R: head passes where base passes; counts equal except the added KIT-312 tests.
- test-workflow-omics-binding-steps.R: stale snapshot, fails on base and head alike; head differs by one added recorded parameter (protected_features).
- All other files: same.
