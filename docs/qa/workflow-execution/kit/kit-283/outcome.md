# KIT-283 outcome

**Part 2 (the reference-route product change): prepared, not adopted, not audited, not merged: superseded by VAL-429** (the owner decided that the R reference route is not adopted for Windows; the native rollup and the fast writer are ported under a new ticket).

What exists on this branch:
- Step one (memory measurement): `plan.md`, scripts, `m0-record.md`, `w0-record.md`, `m1-record.md` (with the auditor's corrections Q-A to Q-E and the owner's eight facts), result tables in `m0-results/` and `m1-results/`, `runs.tsv` (every run, its purpose and conclusion).
- Part 2, as written and not adopted: tests (`tests/testthat/test-kit283-reference-rollup-route.R`, one expectation in `test-workflow-operation-registry.R`), code (`R/utils_workflow_dia_qc_rollup.R`, `utils_workflow_execution.R`, `utils_workflow_analysis_record.R`, `utils_workflow_operations.R`, `mod_prot_qc_peptide_rollup.R`), NEWS entry, ledger row `VAL-<merge-283>`, W1 notes in `packaging/verify/check-internal.R` and `check-reference-rollup.R` (never dispatched). Its one verification run (46366700478) is recorded in `product-run-record.md`; no further run was sent.
