# Merge train 39 of 2026-11-30: KIT-228 (a Summary Save that does not publish a new integration input removes the earlier one)

**Not stacked.** Branched from `origin/v0.9-staging` at `94ee2aef2dfdf4901ebde522b219c9ea4311ceb5` (VAL-404). Branch `merge-train-20261130a`, worktree `/home/doktersmol/Projects/APAF/MultiScholaR-train39`.

## Run

**Run id 46322355570** (`run-tests train39-58abe59a`), request `.github/run-tests/requests/train39-58abe59a.json` on `run-tests` (commit 2d3a757df). Package commit (head, bound by the run): `58abe59a516fd7fa875c8edf55fc3d20477b39ab`; base `94ee2aef2dfdf4901ebde522b219c9ea4311ceb5`.
55 files (the 54 of KIT-228's D2 comparison, plus `test-kit219-enrichment-files-current.R`), 4 shards per side, `check` true on both sides, `blas` reference, env `MULTISCHOLAR_TRX_MANIFEST_NOTE=1`, per-file timeouts 120 min for `test-kit247-design-resave.R` and the four GUI-entry files (45 min otherwise; `test-kit266-limpa-combined-qc-figure.R` and `test-prot-norm-core.R` are not in scope).
Files are dealt by position; the order puts `test-kit247-design-resave.R` (about 69 min) alone with 12 short files in shard 4 and balances the other three shards at about 59 test minutes.
**Plan and ceiling:** ceiling 45 core-hours (675 job-minutes; core-hours = job-minutes x 4 / 60). Expected about 600 job-minutes (about 40 core-hours): 2 x (247 test + 4 x 10 setup) = about 574, checks about 23, plan and results about 2.

Predictions (`merge-train-20261130a-predictions.tsv`, committed at 58abe59a before the request): every file the same as its latest staging record (train 38 for the files it ran, train 37 otherwise; equal to KIT-228's D2 base for all 53 files); `test-kit228-integration-input-refused-save.R` only-on-head 179/0/0/0; `test-kit219-enrichment-files-current.R` 157/0; R CMD check identical on both sides (0 ERROR, 3 WARNING, 3 NOTE, 6 findings).

## Train

| Order | Ticket | Branch head | Merge commit | Ledger rows | Audit |
|---|---|---|---|---|---|
| 1 | KIT-228 | `origin/kit-228` 7ff5980b | the merge of `merge-train-20261130a` (head 5e487668) into `v0.9-staging` on 2026-11-30 (on the train branch: ad68fc477) | `VAL-411` (the ticket's row, after VAL-404; VAL-393 added to its source column; the coordinator numbers it and sets the date and status at landing) | AUDIT-KIT-228-impl-20261126, "Closure check after the further correction (2026-11-30)": MERGE |

Head bound by the run: `58abe59a` (the merge commit `ad68fc477` plus the predictions file; later commits are under `docs/` only).

### Conflicts

`git merge --no-ff origin/kit-228` conflicted in `docs/methods-decision-ledger.md` only (one hunk at the end of the VAL rows). `NEWS.md` merged without conflict (the one unreleased heading kept; package version 0.9.0). Resolution: staging's rows (VAL-394 to VAL-404) kept whole, the KIT-228 row inserted after VAL-404 as `VAL-411` with `VAL-393;` added at the start of its source column; no other row touched (the diff of the ledger against staging is one added line).

### The train against staging (outside docs/)

See the hand-back: `git diff --stat origin/v0.9-staging...HEAD -- . ':!docs'`.

## Result

Run **46322355570**, success (13 jobs, none failed, none skipped but `scripts`); 55 files; no timeout, no crash, nothing withheld; one watch, no re-send of any file.

- Head: 55 files, passed 10,482, failed 232, errors 0, skipped 47; ok 48, failed 7.
- Base: 54 present (the new file absent), passed 10,303, failed 232, skipped 47; ok 47, failed 7.
- Base versus head: **same 54, only-on-head 1**; new-failure 0, message-changed 0, count-changed 0, fixed 0. Clean under the rule.
- Every head count equals the prediction (0 mismatches against `merge-train-20261130a-predictions.tsv`), and every base count equals the latest staging record (train 38 where it ran the file, train 37 otherwise).

| File | Predicted | Got (base, head) | Verdict |
|---|---|---|---|
| test-kit228-integration-input-refused-save.R | only-on-head 179/0/0/0 | absent, 179/0/0/0 | only-on-head, as predicted |
| test-kit219-enrichment-files-current.R | 157/0/0/0 | 157/0/0/0 both | same |
| test-gui-entry-lipidomics.R | 19/16 | 19/16 both | same |
| test-gui-entry-metabolomics.R | 57/48 | 57/48 both | same |
| test-gui-entry-proteomics.R | 92/101 | 92/101 both | same |
| test-gui-entry-transcriptomics.R | 16/13 | 16/13 both | same |
| test-omic-summary-module.R | 1675/28 | 1675/28 both | same |
| test-omics-summary-core.R | 676/25/0/2 | 676/25/0/2 both | same |
| test-module-ci-trx-summary.R | 87/1 | 87/1 both | same |
| test-kit247-design-resave.R | 188/0 | 188/0 both (4,065 s on head, limit 120 min) | same |
| test-kit264-trx-export-current.R | 85/0 | 85/0 both | same |
| test-workflow-integration-input.R | 240/0 | 240/0 both | same |
| test-kit207-summary-head-guard.R | 292/0 | 292/0 both | same |
| the other 42 files | latest staging record | same | same |
| R CMD check | identical | base 0 ERROR, 3 WARNING, 3 NOTE; head the same; 6 findings on both, 0 only on head, 0 only on base | identical |

Tables beside this file: `merge-train-20261130a-compare.tsv`, `-check-compare.txt`, `-tests-head.tsv`, `-tests-base.tsv`.

## Cost

**590.55 job-minutes = 39.37 core-hours** (core-hours = job-minutes x 4 / 60), summed from the jobs API. Ceiling 45 (675 job-minutes): 87 %. Expected about 600: 2 % under. Tests head 286.87 (shards 71.90, 77.70, 56.77, 80.50), tests base 273.85 (54.72, 63.65, 75.20, 80.28), check head 16.25, base 12.65, plan 0.40, results 0.53. Longest shard 80.5 job-minutes (the shard with `test-kit247-design-resave.R`) of 300.

## Closing

KIT-228's full suite is folded into the next full-suite checkpoint: this run is the merge check of the files the ticket's change can reach, not the full suite. **KIT-228 closes on that checkpoint run's id**, which the coordinator records; this train does not close it.

At landing the coordinator fills `VAL-411` (number, date, status of the ledger row) and the merge of `merge-train-20261130a` (head 5e487668) into `v0.9-staging` on 2026-11-30.

## Merge record (coordinator)

Landed on `v0.9-staging` on 2026-11-30 by `git merge --no-ff origin/merge-train-20261130a` onto f0372ba1 (staging had gained ledger rows VAL-405 to VAL-410 since the train's base 94ee2aef; no code change between them). The ledger was resolved by keeping staging's rows and inserting the KIT-228 row after VAL-410 as VAL-411. The staged changes outside `docs/` were exactly the train's: `NEWS.md`, `R/utils_workflow_integration_input.R`, `R/utils_workflow_summary.R` and the new `tests/testthat/test-kit228-integration-input-refused-save.R` (4 files, 855 insertions, 23 deletions). Comparison run 46322355570: 54 files same, 1 only on head (179 passed, 0 failed), R CMD check identical; 39.37 core-hours of a 45 ceiling. KIT-228's full suite is folded into the next full-suite checkpoint (train 40), and the ticket closes on that run's id.
