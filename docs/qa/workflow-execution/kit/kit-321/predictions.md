# KIT-321 predictions (written before any run)

Ticket r0.2 (sha256 0daea57f50e8ff85452dda3f2549d00f5a120e377c778a7327131c317fcf3fe3). Head `150da8e6e` on branch kit-321 (code, tests, NEWS). Base for request A:
`87e247b47` (branch `kit-321-base`) = v0.9-staging `eb246fdb9` plus the final test file, no code change. Base for request B: `eb246fdb9`.
Env `MULTISCHOLAR_TRX_MANIFEST_NOTE=1`, `blas: reference`, `sva` extra. Classes (failed, error, pass) are the prediction, not expectation counts.

## Request A: `test-kit316-ruv-diagnostics-panel.R`, base against head, R CMD check and install on both

Head: every block passes (new A1 to A11 and the edited T13), 0 failed, 0 errors. Skips only for a missing package (instrument gap, not a result).

Base, by block:
- T13 (edited): failed (two in-process calls instead of one, no pending, two log lines).
- A1: failed (parts are cheap and shuffle; pending is NULL).
- A2, A3, A8: 1 error each, at `local_mocked_bindings(ruvDiagnosticsNotice = ...)`: the function is absent on base, so no expectation runs. This is the stated reason; the notice order then has its first evidence on head.
- A4: failed (no control after a time-out, 0 instead of 1).
- A5: 1 error (unused argument `pending`).
- A6: passes on both (guard).
- A9: failed (two calls on entry instead of one; pending NULL).
- A10: failed (no pending sentence in the output).
- A11: failed (the two keys are absent, so the first expectation fails and the number checks error on a NULL).
- The other existing blocks of the file: pass on both.
Verdict for the file: `fixed` for the failing blocks (base failures, head passes); the compare shows no head-only failure.

R CMD check: 0 errors, 3 warnings, 3 notes on both sides, nothing head-only (the diff adds two functions and two table entries, all `@noRd`). Install OK.

## Request B: dependents, base `eb246fdb9` against head `150da8e6e`, no check (ran in A)

Same (expected, 12 files): `test-kit316-ruv-diagnostics.R`, `test-kit261-norm-run-button.R` (managed Compute), `test-kit307-ruv-control-list-lines.R`, `test-kit308-ruv-uncorrected-not-tested.R`, `test-kit309-lipid-metab-app-route.R`, `test-kit312-gui-control-list.R`, `test-omic-norm-ruv-design.R`, `test-prot-05c-norm-module-seams.R`, `test-prot-norm-worker-figures.R` (managed proteomics guard), `test-omic-gui-config.R`, `test-kit129-run-path.R`, `test-prot-norm-core.R`.
Not same, `message-changed` or `count-changed` on expectations that already fail on both sides (VAL-410 stored references), 4 files, no new failure:
- `test-trx-norm-module.R`: in-process steps (the rendered `ruv_diag_assay1` and the alt text of `ruv_diag_d3_assay1`).
- `test-omic-da-module.R` and `test-omic-summary-module.R`: transcriptomics journeys, store-entry counts lower (the in-process shuffle products are not saved).
- `test-omic-norm-module.R`: the lipid and metabolomics journeys' registered-output values and head field.
Any file other than these four that is not `same`, and any `new-failure`, is not as predicted.

## Spend prediction

Request A about 10.6 core-h (check on both sides is most of it); request B about 9.3 core-h (`test-omic-da-module.R` the longest at about 11 job-min per side). First pass about 21 core-h, ceiling 28; total cap 36 with one correction pass of about 7.2 (ceiling 8). Core-h = job minutes x 4 / 60.

# Correction pass (VAL-677; the one correction pass, run 47621093006 having been ruled a VAL-54 instrument re-send)

Fixed head `013c17726` (code: isolated deferred compute (I-01), pending derived from the head's products by `ruvDiagnosticsPendingStage` (I-02), one pending control for all rows (I-07), docs (I-06), NEWS (I-05)). Written before any run of the pass.

## Request R1: fail-first pair, `test-kit316-ruv-diagnostics-panel.R`, base `9bf8202bc` (the prior code head `9983fabad` plus the new tests, no code change; branch kit-321-base2) against head `013c17726`, no check
Base, by block (failed expectations, not errors):
- I-01 test: both rounds fail at `expect_no_error(domain$stored())` ("Can't access reactive value 'normalization_log' outside of reactive consumer") and the log expectation after it. If the recording subclass of the mock session cannot be built, that is an instrument failure, not a result.
- A9 (amended): fails (pending NULL where `before` is expected, for the head holding its cheap part).
- I-02 test: fails (pending NULL after returning to the tab after a run, and for the restored head).
- A5 (later row): fails (a later row draws the pending sentence and a control of its own).
Everything else in the file passes on base. Head: all blocks pass, 0 failed, 0 errors, 0 skipped.

## Request R2: base `eb246fdb9` against head `013c17726`, install and R CMD check on both sides
Files: the panel file, `test-omic-norm-module.R`, `test-trx-norm-module.R`, `test-omic-da-module.R`, `test-omic-summary-module.R`, `test-module-ci-trx-app.R`. Shards 4.
- Panel file: head 0 failed 0 errors (base has the old file: verdict `count-changed`).
- The four module files: `message-changed`, as in run 47621089032 (expectations that fail on both sides for VAL-410), no new failure, no count change. A changed message list beyond the labels of that run (omic-norm-module `(b)`/`(b, c)` rows, trx-norm-module `(b-trx)` rows, omic-da-module `(b) in process`, omic-summary-module `(b)` rows) would be reported.
- `test-module-ci-trx-app.R`: `same`.
- R CMD check: 0 errors, 3 warnings, 3 notes, identical both sides; install OK.
Spend: R1 about 2.7 core-h, R2 about 12 core-h (from actuals: panel shape 4.10 with check, module shape about 1.3 core-h per job); cumulative about 44 of the cap 48 (29.05 spent).

# N-01 correction pass (VAL-678; ceiling 14 core-h on top of 48, cap 62)

Fix head: the commit that holds the `ruvDiagnosticsPendingStage(held, runner, stage)` change. Base for (a): `013c17726` code plus the new test, no code change.

## Request (a): fail-first, `test-kit316-ruv-diagnostics-panel.R`, base against head, no check
- Base: the N-01 test fails (pending `before` instead of NULL after returning with the after stage complete, and for the restored project), then errors at its last three lines (the helper has two arguments on base: "unused argument"). So 2 failed expectations plus 1 error in that block; the helper-level error is a consequence, not a separate result.
- Head: all blocks pass, 0 failed, 0 errors (about 820 passed). Every other block passes on both sides (A9, I-02, I-01 included).
Estimated cost 1.9 core-h.

## Request (b): the panel file, `test-omic-norm-module.R`, `test-trx-norm-module.R`, `test-omic-da-module.R`, `test-omic-summary-module.R`, `test-module-ci-trx-app.R`, install and R CMD check on both sides; base `013c17726`, head = the fix
- Panel file: base (old code, panel file as at 013c17726, without the N-01 test) 0 failed; head 0 failed, 0 errors: verdict `count-changed` (more passed on head).
- Four module files: `same` (base 013c17726 and head differ in no code path they drive: the change is the stage derivation on a head after a run, which their journeys re-enter only through the same labels already moved; they fail on both sides for VAL-410). If any is `message-changed` against 013c17726 it is reported, not a new failure.
- `test-module-ci-trx-app.R`: `same`. R CMD check 0 errors, 3 warnings, 3 notes identical both sides; install OK.
Estimated cost 12 core-h (R2 of the first pass: 10.62).
