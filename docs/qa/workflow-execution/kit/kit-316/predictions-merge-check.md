# KIT-316 merge check: predictions (committed before the request `kit316-mergecheck-1`; VAL-665)

A file of its own, so that `predictions.md` keeps its bytes (sha256 667f0e81..., VAL-660).

**Bounded item.** The merged kit-316 head (the commit that holds this file) against origin/v0.9-staging fb308d45f, in the
both-sides form: 150 test files on both sides in full, R CMD check (with build and install) on both sides, 8 shards,
`extra_packages` sva, `MULTISCHOLAR_TRX_MANIFEST_NOTE=1`, reference BLAS, file limit 45 minutes
(`test-kit277-resave-carried-through.R` 60, `test-kit247-design-resave.R` 90). Staging was not merged again: it is ahead of
fb308d45f by two ledger rows only (VAL-664, VAL-665; `docs/methods-decision-ledger.md`), so fb308d45f is the base.
Budget: the run's own integration allowance, 110 core-h (VAL-665), on neither the engineering nor the simulator line.
Projection: about 100 core-h (head tests about 50, base tests about 48, checks 2.2). One send; a mechanics failure with no
result may be sent again once under a new name (VAL-54). Exit: the per-file table against the lines below.

The files: the 126 of full pass 47538012342; 22 more that name one of the 113 top-level names this ticket adds or changes
in `R/`; `test-kit320-batch-exact-se.R` and `test-val643-lipid-metab-default-ruv.R` for the merge itself.

## Per file

**M1. The two KIT-316 files** (`test-kit316-ruv-diagnostics.R`, `test-kit316-ruv-diagnostics-panel.R`): absent on the base;
on the head no failure, no error. The panel file holds the two expectations corrected for VAL-643 (3) (T12 and the T9
guard: `groups_all_features`, and `technical_replicates` with technical replicates). Where a failure here would be the
merge's doing and not a slip of the correction: the batch-option tests (D1's cost clause, D7 after `batch_in_model`),
since KIT-320 made the shipped batch-only step exact; any test that runs the legacy transcriptomics grid, since KIT-318
changed its counts. None is predicted.

**M2. Edited by this ticket, passing on both sides:** `test-kit261-norm-run-button.R` (more expectations on the head: the
order pin and the Compute test), `test-omic-norm-ruv-design.R`, `test-prot-norm-worker-figures.R`. No failure on either side.

**M3. The eight that differ between the sides, failing on both** (stored references; VAL-410). On the head the same steps
as in pass 47538012342 carry this ticket's additions, in the four classes and no other: registered operations, registered
outputs and UI digests, counts of store entries, the worker's operations and notices.
`test-workflow-operation-registry.R`, `test-workflow-omics-declarations.R`, `test-workflow-omics-binding-steps.R`,
`test-workflow-trx-declarations.R`, `test-omic-norm-module.R`, `test-trx-norm-module.R`, `test-omic-da-module.R`,
`test-omic-summary-module.R`. The counts on both sides have moved since that pass with what staging gained (KIT-313 head B,
KIT-318, KIT-320, VAL-643 (3)); the prediction is on the head-only messages, not on the counts. No state, table, existing
figure, statistic or output hash differs between the sides in a head-only message.

**M4. The fourteen that fail the same on both sides**, message for message: `test-dia-limpa-ruv-rules.R`,
`test-gui-entry-proteomics.R`, `test-gui-entry-transcriptomics.R`, `test-gui-entry-lipidomics.R`,
`test-gui-entry-metabolomics.R`, `test-kit127-omics-ruv-factors.R`, `test-kit254-omics-correlation-skip.R`,
`test-module-ci-trx-norm.R`, `test-module-ci-trx-qc.R`, `test-module-ci-trx-summary.R`, `test-omic-design-module.R`,
`test-omic-enrich-module.R`, `test-prot-norm-core.R`, `test-prot-ruv-factors-in-model.R`.

**M5. Every other file (125): the same on both sides**, whatever its status. Expected `ok`, except
`test-workflow-saved-da.R`, which failed the same on both sides of KIT-320's merged-tree run 47577262372 (753 passed,
198 failed) and is expected to do so here. The 22 files added by the grep have no earlier record on this ticket; a file
among them, or among the 126, that fails the same on both sides is staging's and is reported, not a result of this ticket.

**M6. What would be a finding:** a file that fails on the head and not on the base (other than M3's messages); a file
whose head-only message is outside the four classes; any failure in M1 or M2.

## R CMD check

The same on both sides: 0 errors, 3 warnings, 3 notes; no finding on the head only; the package installs on both sides.
