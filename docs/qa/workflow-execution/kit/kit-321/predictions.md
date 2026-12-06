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
