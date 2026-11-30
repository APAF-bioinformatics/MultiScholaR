# KIT-283 product change: verification plan and predictions (written before the request is sent)

Status: the change is PREPARED on branch `kit-283`, not adopted. The owner has not yet judged the memory figures (VAL-422's condition, `m1-record.md`); nothing merges until the owner's word and an independent audit. Linux with the native route available must behave byte for byte as before.

## What changed (by file)

| File | Change |
|---|---|
| `R/utils_workflow_dia_qc_rollup.R` | new `chooseDIAPrecursorRollupRoute` (P-1: `"p14"` = native where `diaRollupNativeInfo()` admits it, else reference; `"reference"` always reference), `chooseDIASampleFilterMode` (Q-2: `"physical"` = `"legacy"` where the fast writer is unsupported), `workflowFixedForVariant` (the reference route records backend `legacy`), `diaReferenceLimitMessage` (P-4: the two limits in plain words), the description and notice constants; the in-process rollup and sample filter use the choosers and record the variant that ran only when it is not the default; the rollup's result text carries the notice for the reference description |
| `R/utils_workflow_execution.R` | the validator no longer calls `diaRollupNativeInfo()`; the two worker handlers use the choosers and return `variant_ran` only when it differs from the dispatched variant; `completeWorkflowAction` records `value$variant_ran %||% variant` and the matching fixed constants (Q-1); the managed step's failure text uses the plain limit sentence for the rollup |
| `R/utils_workflow_analysis_record.R` | replay records the variant that ran (`value$variant_ran`), as the completion does |
| `R/utils_workflow_operations.R` | registered variants: rollup `c("p14", "reference")`, sample filter adds `"legacy"` (defaults unchanged) |
| `R/mod_prot_qc_peptide_rollup.R` | the success notification names the reference implementation when the result text carries the notice; the error notification uses the plain limit sentence |
| `tests/testthat/test-kit283-reference-rollup-route.R` (new), `test-workflow-operation-registry.R` (line 55) | tests T1 to T10; the one existing expectation changed by the ticket's own instruction (registered variants of the rollup: `"p14"` becomes `c("p14", "reference")`, exact equality kept) |
| `NEWS.md`, `docs/methods-decision-ledger.md` | one NEWS entry under the unreleased heading; one ledger row, id `VAL-<merge-283>` |
| `packaging/verify/check-internal.R`, `packaging/verify/check-reference-rollup.R` (new) | W1 (not dispatched): notes printing page hashes of the reference rollup and the legacy sample filter on a fixture, in the check's own process and in a child R |

Not touched: the 10,000-protein limits, the 32 MiB dictionary limit, the native route, the gate `diaRollupNativeInfo`, the declaration's kernel and `fixed`, scientific code, `tools/profiling/`, the fixture helper. Texts are drafts for the owner's wording pass.

## Request (one file, `.github/run-tests/requests/kit283-product-<head>.json`)

- `package_commit`: the head of `kit-283` once pushed. `base_commit`: `f1c38eaef` (staging `647e29fb` or later merged, plus the new tests only: its `R/` is staging's, so a base failure of a new test is the failing-first evidence and every other file is a regression comparison against staging's code).
- `tests` (31 files; scope = the files that call the changed functions or read the registry, found by the dependents grep: `completeWorkflowAction`, `setWorkflowStepProvenance`, the registry, the two handlers, the in-process steps, the handoff text, the managed step; four heavy dependents are left out, see limits): test-kit283-reference-rollup-route.R, test-workflow-operation-registry.R, test-workflow-saved-qc-rollup.R, test-workflow-execution.R, test-workflow-execution-launch-record.R, test-workflow-execution-adapters.R, test-workflow-analysis-record.R, test-perf-107.R, test-perf107-audit.R, test-perf-105.R, test-perf-103.R, test-perf-106.R, test-perf106-repair-v2.R, test-perf107-consumers.R, test-prot-02b-qc-peptide-module-contracts.R, test-prot-02n-qc-peptide-rollup-shared.R, test-prot-02q-qc-peptide-orchestrator-shared.R, test-module-ci-prot-peptide-qc.R, test-kit252-managed-failure-text.R, test-workflow-checkpoint-dia-state.R, test-workflow-dia-products.R, test-workflow-prot-declarations.R, test-workflow-bulk-relational.R, test-workflow-kit-harness.R, test-workflow-checkpoint-harness.R, test-prot-qc-core.R, test-workflow-omics-worker.R, test-workflow-omics-binding-steps.R, test-workflow-lipid-declarations.R, test-workflow-metab-declarations.R, test-workflow-trx-declarations.R.
- `shards` 3 (per side, 3 test jobs each), `file_timeout_minutes` 45, `check` true, `blas` reference, `extra_packages` none.

## Predictions (committed before the request)

1. `test-kit283-reference-rollup-route.R`: on base (no product change) every one of T1 to T10 has at least one failing or erroring expectation (T3 and T7 pass two expectations each on base; the rest error because the new functions do not exist): failed + errors at least 10, status failed. On head: 52 passed, 0 failed, 0 errors, 0 skipped.
2. `test-workflow-operation-registry.R`: base 1 failed (the variants expectation); head 0 failed; the passed count differs by exactly that one expectation.
3. Every other file in scope: identical on base and head (verdict `same`): same passed counts, same failures with the same messages. Any file failing on both sides fails identically (not expected).
4. `R CMD check`: the same findings on both sides (no new ERROR, WARNING or NOTE on head; the new helpers are `@noRd`).
5. Linux behaviour: no existing test that runs the native route changes. The new tests do not run the native route.
6. Not predicted (not established by this run): whether `finishDIAReferencePeptideStep` accepts the arrow-writer mode's output (`counts` NULL) end to end; the W1 lines; the Windows run. Those are W1's (Windows library stage, not dispatched here).

## Budget

Tests: 31 files, about 31.7 test minutes per side (seconds from the committed train tables where the file was timed; 60 s assumed for the new file), 3 shards per side, set-up about 10 minutes per test job: 6 x 10 + 2 x 31.7 = 123; `check` about 2 x 13 = 26; plan and results about 2: **about 151 job-minutes = 10.1 core-hours expected, ceiling 1.5 x = 226 job-minutes = 15.1 core-hours.** Spent so far in this ticket: about 7.7 (step one). Whole ticket: 27.9 expected / 96.1 ceiling: this request plus W1 (1.5 expected) leaves the ticket at about 19.3 expected.

## W1 (written, not dispatched)

`packaging/verify/check-internal.R` now ends, on both platforms, with notes (never failures): the reference rollup and the sample filter's `legacy` mode run on a 128-row fixture of plain arithmetic in the check's own process and in a child R (processx), printing "W1 reference rollup rows / pages sha256 / summary sha256" and the same three for the filter, and "W1 the child R's lines equal this process's". Dispatch (by the coordinator after the audit): `distributable.yml`, stage `library`, platform `windows`, ref `kit-283`; the Linux comparator: stage `library`, platform `linux` on the same ref (its lines are compared by hand with the Windows ones). Expected: six lines identical in process and child, and identical between the platforms; if the child R cannot find the bundle's library under `--vanilla` the child lines read "W1 error" (not predicted either way).
