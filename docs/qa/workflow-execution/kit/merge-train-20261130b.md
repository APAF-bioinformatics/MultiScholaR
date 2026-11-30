# Merge train 40 of 2026-11-30: KIT-277 (a changed design is carried through) and KIT-280 (rule B and the flag in the proteomics missing-value filter); the full-suite checkpoint

**Not stacked.** Branched from `origin/v0.9-staging` at `18c9b0e85e40735b816321257e9848e1b5fcf951` (train 39 landed: KIT-228 = VAL-411). Branch `merge-train-20261130b`, worktree `/home/doktersmol/Projects/APAF/MultiScholaR-train40`.
This is the programme's owed full-suite checkpoint; it is also the run on which KIT-228 closes (its record said so).

## Train

| Order | Ticket | Branch head | Merge commit | Ledger rows | Audit |
|---|---|---|---|---|---|
| 1 | KIT-277 | `origin/kit-277` a9bba21c | the merge of `merge-train-20261130b` (head e0cf81cb) into `v0.9-staging` on 2026-11-30 (the two merges are separate commits on the train branch) | `VAL-417` | AUDIT-KIT-277-impl-20261130: MERGE AFTER; repairs done (sections B, G, finding I10) |
| 2 | KIT-280 | `origin/kit-280` 53ad2222 | as above | `VAL-418` and `VAL-419` (the branch carries two rows: the ticket's, and the correction of VAL-142 (2) and VAL-149) | AUDIT-KIT-280-impl-20261130: MERGE AFTER; record items done (section "Merge train", finding I07) |

Head bound by the run: `64c81bd277e8aafd7283f87c39a9ac06dc0b4abf` (the second merge plus the predictions file; later commits are under `docs/` only).

### Conflicts

- `git merge --no-ff origin/kit-277`: conflicts in `docs/methods-decision-ledger.md` and `NEWS.md` only. NEWS: staging's KIT-219 bullet and the KIT-277 bullet both kept under the one unreleased heading. Ledger: staging's rows kept whole; the branch's row added after VAL-411 as `VAL-417`.
- `git merge --no-ff origin/kit-280`: conflict in `docs/methods-decision-ledger.md` only (NEWS, the templates and `R/utils_workflow_dia_da.R`, which both tickets change, merged without conflict). Its two rows added after the KIT-277 row as `VAL-418` and `VAL-419`.
- The ledger diff against staging is three added lines; no other row touched. Package version stays 0.9.0.

## Declaration (committed and pushed before the request)

**Purpose.** The full-suite checkpoint: every test file, one process per file, base (staging 18c9b0e8) against head, R CMD check on both sides. One run. Closes KIT-228.

**Scope: the full suite**, 542 test files on the head (540 on the base; the two new files are KIT-277's and KIT-280's). Settings: 20 shards per side (train 37's full suite used 20), `file_timeout_minutes` 45; `file_timeouts` 120 for `test-kit247-design-resave.R` and the four GUI-entry files, 90 for `test-kit277-resave-carried-through.R`, `test-kit266-limpa-combined-qc-figure.R` and `test-prot-norm-core.R`, 60 for `test-prot-missing-value-counts.R`, `test-prot-norm-input-current.R` and `test-kit129-run-path.R`;
`env` `MULTISCHOLAR_TRX_MANIFEST_NOTE=1`; `check` true on both sides; `blas` reference; `os` ubuntu-22.04. Files are dealt by position (greedy by the committed seconds of trains 37 to 39 and the two tickets' own runs: `test-kit247-design-resave.R`, about 69 min, sits in one shard; the other shards are 33 to 45 test minutes).

**Ceiling.** Train 37's measured full suite was 1,750.15 job-minutes = 116.68 core-hours (core-hours = job-minutes x 4 / 60). x 1.25 = **145.85 core-hours = 2,187 job-minutes** (under the 320 core-hour hand-back limit). **Expected about 1,875 job-minutes (125 core-hours):** 2 x (719 test minutes + 20 shards x 10 setup) = about 1,840, checks about 30, plan and results about 2; the 7 % over train 37 is the two new files (KIT-277's file alone took 37.6 min) and the two files train 37 did not have.

**Predictions** (`merge-train-20261130b-predictions.tsv`, every file; committed at 64c81bd2): base = the latest full-run record of the file (train 37's table, updated by trains 38 and 39: they differ from train 37 in no count), head `same` except:

| File | Base | Predicted head | Verdict | Source |
|---|---|---|---|---|
| test-kit277-resave-carried-through.R | absent | 252/0/0/1 | only-on-head | KIT-277 audit G; cp-r2 |
| test-kit280-prot-threshold-values.R | absent | 149/0/0/0 | only-on-head | KIT-280 second pass |
| test-kit247-design-resave.R | 188/0 | 190/0 | count-changed | KIT-277 I01 (restored expectations) |
| test-prot-norm-core.R | 1555/307 | 1543/319 | message-changed | KIT-280 R2, +12, VAL-394 WAIT |
| test-gui-entry-proteomics.R | 92/101 | 79/114 | message-changed | KIT-280 R2, +13, WAIT |
| test-omic-qc-module.R | 156/4 | 153/7 | new-failure | KIT-280 R2, +3, declared WAIT |
| test-workflow-analysis-record.R | 351/0 | 353/0 | count-changed | KIT-280 R2 |
| test-kit227-report-ruv-sentences.R | 186/0 | 189/0 | count-changed | KIT-280 R2 |
| the other 534 files (including the 12 of KIT-277's I10 and the 8 of KIT-280's I07) | train 37/38/39 | same | same | audits |
| R CMD check | 0 ERROR, 3 WARNING, 3 NOTE | identical | nothing only on head | |

Not derivable from committed tables: the two tickets together (no run had both). `R/utils_workflow_dia_da.R` is changed by both; the numbers above are each ticket's own, and KIT-277's audit finds no effect on the KIT-280 files. A difference there is a RESULT: reported, not repaired.
Totals expected: 542 files; same 534, only-on-head 2, count-changed 3, message-changed 2, new-failure 1; no `fixed`. Any difference outside this declaration is a RESULT.

## Run

**Run id 46330558817** (`run-tests train40-64c81bd2`), request `.github/run-tests/requests/train40-64c81bd2.json` on `run-tests` (pushed as 5b22d0be9). Package commit `64c81bd277e8aafd7283f87c39a9ac06dc0b4abf`, base `18c9b0e85e40735b816321257e9848e1b5fcf951`. One watch.

## Result

Run **46330558817**: success (45 jobs; none failed; `scripts` skipped); no timeout, no crash, nothing withheld; one watch; no file re-sent.

- Head: 542 files, passed 57,709, failed 1,278, errors 13, skipped 587; ok 504, failed 38.
- Base: 542 files (2 absent), passed 57,235, failed 1,219, errors 16, skipped 586; ok 501, failed 39.
- Base versus head: same 531, only-on-head 2, count-changed 3, message-changed 4, new-failure 1, fixed 1.
- **Eight non-same verdicts match the declaration exactly** (counts and verdicts): the two new files (252/0/0/1 and 149/0/0/0), `test-kit247-design-resave.R` 188 to 190/0, `test-prot-norm-core.R` 1555/307 to 1543/319, `test-gui-entry-proteomics.R` 92/101 to 79/114, `test-omic-qc-module.R` 156/4 to 153/7 (new-failure, declared WAIT), `test-workflow-analysis-record.R` 351 to 353, `test-kit227-report-ruv-sentences.R` 186 to 189. The 12 files of KIT-277's I10 and the 8 of KIT-280's I07 are `same`.
- **Every head count equals its prediction (542 of 542).** Three verdicts differ from the declaration (below). Per the rule, nothing was changed or re-run.
- R CMD check: identical on both sides (0 ERROR, 3 WARNING, 3 NOTE; 6 findings; none only on head, none only on base): HELD.

### Unpredicted verdicts (a RESULT, reported, not repaired)

| File | Base (recorded) | Base (this run) | Head (predicted = got) | Verdict (predicted) | Reading |
|---|---|---|---|---|---|
| test-workflow-omics-binding-steps.R | 57/2 | 57/2 | 57/2 | message-changed (same) | A real head effect: the failing expectation (the characterisation of the lists the bindings own against the stored snapshot) already failed on staging with 53 parameters in `actual` against 51 expected; on the head `actual` has 54. KIT-280 adds one declared parameter. KIT-280's audit does not list this file (it says the binding steps are not in scope): the file was not run with KIT-280's code before. Count unchanged; two failures on both sides with different messages (also the lipidomics step description and input digests). |
| test-workflow-trx-declarations.R | 313/31 (train 37) | 221/0/2 errors | 313/31 | message-changed (same) | The base side does not equal its record: the file stopped at an error, `there is no package called 'diffobj'` (needed to print the diff of a failing expectation), after 221 passes. Head (313/31) equals the record. Looks like an instrument or library difference in the base job (the same message appears in 3 base failures and none on head), not an effect of the two tickets: the head is as recorded. Not re-sent (a verdict that differs from the prediction is not an infrastructure crash with no result). |
| test-utils-test-mode.R | 60/0 (train 37) | 58/0/1 error | 60/0 | fixed (same) | The same: base error `no package called 'diffobj'` at `collect_state_digest() returns md5 hash for existing report files` (`:282`); the head passes (60/0, as recorded). |

Decision for the coordinator: the head is clean against every prediction; the three rows are base-side (two with a missing `diffobj` in the base job) or a KIT-280 message change on a file that already failed (binding-steps). Whether the two base-side rows are re-sent once as an instrument defect, or accepted, is your call.

Tables beside this file: `merge-train-20261130b-compare.tsv`, `-check-compare.txt`, `-tests-head.tsv`, `-tests-base.tsv`.

## Cost

**1,899.18 job-minutes = 126.61 core-hours** (core-hours = job-minutes x 4 / 60), summed from the jobs API (skipped `scripts` job excluded). Ceiling 145.85 (2,187 job-minutes): 87 %. Expected about 1,875: 1.3 % above. Longest shard 82 job-minutes (`tests base 1`), 27 % of 300; check head 11.08, base 10.27.

## Closing

This is the full-suite checkpoint (542 files per side). **KIT-228 closes on this run's id, 46330558817**, subject to the coordinator's decision on the three rows above (none involves a KIT-228 file: `test-kit228-integration-input-refused-save.R` is 179/0 on both sides, `same`). KIT-277 and KIT-280 are green against their declared predictions.

At landing the coordinator fills `VAL-417`, `VAL-418`, `VAL-419` (numbers, dates, statuses) and the merge of `merge-train-20261130b` (head e0cf81cb) into `v0.9-staging` on 2026-11-30.

## Why the base side lacked `diffobj` (coordinator ruling (1); read from the 40 per-shard artifacts `shard-base-1..20`, `shard-head-1..20` of run 46330558817; each has its own `library.tsv`)

- The two files ran in shard 11 (positions 91 and 431). On the base side that shard is job `tests base 11`.
- **`diffobj` 0.3.8 is absent from `shard-base-11/library.tsv` (413 packages) and present in the other 39 shard libraries (414 packages each; the head side's shard 11 included).** Nothing else differs: every other package and version is identical in all 40 shard libraries (checked for all 414 package names; only `diffobj` has more than one value).
- So the difference is **one job's library**, not a base-against-head difference of the sides: 19 of 20 base shards and all 20 head shards have `diffobj`; `tests base 11` alone does not. The per-shard CPU rows differ as always (base 11 AMD EPYC 9V74, head 11 AMD EPYC 9V45); `waldo` 0.6.2 and `testthat` 3.3.2 are the same everywhere.
- The mechanism, from the base logs: the expectations failed on the base in that job (`expect_false(is.na(fp))` at `test-utils-test-mode.R:282` and the `expectTrxDeclProducts` ones in `test-workflow-trx-declarations.R`), and `waldo` needs `diffobj` to print the difference of a logical or character vector; without it the failing expectation raised `packageNotFoundError` and the test stopped. Where the library had `diffobj` (head 11) the same files printed their differences and gave the recorded counts.
- Whether the expectations would also fail on the base with `diffobj` present is not known from this run: the head's 313/31 and 60/0 equal the records of train 37, so the files fail as recorded on the head; the base side has no valid result for these two files.
- I did not re-send. The ruling's condition ("if base and head libraries differ in any package or version, list the differences in full and STOP") is met by this one difference, the full list of which is the single row `diffobj 0.3.8` missing from `tests base 11`. **Decision needed from the coordinator:** re-send the two files once on both sides as an instrument defect (the library of one job lacked a package; with ceiling 4.0 core-hours, total 130.6 of 149.85, as ruled), or accept.
- Not looked at: the `check-base` and `check-head` jobs' libraries (their artifacts hold no `library.tsv`); the check findings are identical on both sides.

## Shard 11 (coordinator ruling, 2026-11-30): every file that ran in `tests base 11`

The job whose library lacked `diffobj` ran these 27 files (positions 11 + 20 k). Counts are passed/failed/errors/skipped; "recorded" is the latest staging record (trains 37 to 39). "all equal" = base = head = recorded.

| File | Recorded | Base (this run) | Head (this run) | All equal |
|---|---|---|---|---|
| test-prot-design-log2.R | 226/0/0/0 | 226/0/0/0 | 226/0/0/0 | yes |
| test-kit248-correlation-skip-record.R | 206/0/0/0 | 206/0/0/0 | 206/0/0/0 | yes |
| test-prot-annotation-uniprot-empty.R | 327/0/0/0 | 327/0/0/0 | 327/0/0/0 | yes |
| test-kit280-prot-threshold-values.R | absent | 0/0/0/0 | 149/0/0/0 | n/a: new file, absent on the base (the base shows 0 because the file does not exist there; head 149/0 as predicted) |
| test-workflow-trx-declarations.R | 313/31/0/0 | 221/0/2/0 | 313/31/0/0 | NO |
| test-omics-norm-core.R | 63/0/0/14 | 63/0/0/14 | 63/0/0/14 | yes |
| test-workflow-figure-paths.R | 181/0/0/0 | 181/0/0/0 | 181/0/0/0 | yes |
| test-integration-input-matrix.R | 84/0/0/0 | 84/0/0/0 | 84/0/0/0 | yes |
| test-module-ci-trx-qc.R | 38/0/1/0 | 38/0/1/0 | 38/0/1/0 | yes |
| test-module-ci-trx-design.R | 66/0/1/0 | 66/0/1/0 | 66/0/1/0 | yes |
| test-kit236-report-sentences.R | 321/0/0/0 | 321/0/0/0 | 321/0/0/0 | yes |
| test-prot-04b-design-server-shared.R | 47/0/0/0 | 47/0/0/0 | 47/0/0/0 | yes |
| test-prot-s4-qc-direct-shared.R | 72/0/0/0 | 72/0/0/0 | 72/0/0/0 | yes |
| test-prot-01c-import-module-contracts.R | 438/0/0/0 | 438/0/0/0 | 438/0/0/0 | yes |
| test-metab-02o-da-interactive-volcano-characterization.R | 9/0/0/0 | 9/0/0/0 | 9/0/0/0 | yes |
| test-kit250-organism-dialog.R | 119/0/0/0 | 119/0/0/0 | 119/0/0/0 | yes |
| test-perf-003.R | 137/0/0/1 | 137/0/0/1 | 137/0/0/1 | yes |
| test-general-qc-plotting-direct-shared.R | 9/0/0/0 | 9/0/0/0 | 9/0/0/0 | yes |
| test-prot-02t-qc-peptide-exclusions.R | 32/0/0/1 | 32/0/0/1 | 32/0/0/1 | yes |
| test-prot-02s-identification-evidence.R | 17/0/0/0 | 17/0/0/0 | 17/0/0/0 | yes |
| test-e2e-transcriptomics-screen.R | 0/0/0/1 | 0/0/0/1 | 0/0/0/1 | yes |
| test-utils-test-mode.R | 60/0/0/0 | 58/0/1/0 | 60/0/0/0 | NO |
| test-workflow-gui-capacity-verifier.R | 26/0/0/0 | 26/0/0/0 | 26/0/0/0 | yes |
| test-lipid-01a-qc-update-filtering-characterization.R | 5/0/0/0 | 5/0/0/0 | 5/0/0/0 | yes |
| test-lipid-06-s4-da-result-accessors.R | 11/0/0/0 | 11/0/0/0 | 11/0/0/0 | yes |
| test-metab-01o-qc-module-characterization.R | 0/0/0/0 | 0/0/0/0 | 0/0/0/0 | yes |
| test-workflow-saved-identity.R | 73/0/0/0 | 73/0/0/0 | 73/0/0/0 | yes |

Result: 24 of the 27 files are equal on all three. One is a new file absent on the base by construction. Two differ on the base only: `test-workflow-trx-declarations.R` and `test-utils-test-mode.R`, the two that stopped on the missing `diffobj` (the only three occurrences of that error in `failures-base.txt` are in these two files). No other file in the job was affected. Re-sent: those two only.

**Candidate for the run-tests workflow (not to be done now):** a job should fail at set-up when its library holds a different number of packages from the lockfile, so a missing package stops the job instead of showing as test errors.

## Re-send of the two files (instrument defect, once)

**Run id 46339654835** (`run-tests train40-resend-64c81bd2`), request `.github/run-tests/requests/train40-resend-64c81bd2.json` (pushed as 21372aeb0): `test-workflow-trx-declarations.R` and `test-utils-test-mode.R`, base `18c9b0e8`, head `64c81bd2`, 1 shard per side, no check, `MULTISCHOLAR_TRX_MANIFEST_NOTE=1`, default timeouts. Ceiling 4.0 core-hours (total 130.6 of 149.85). Library check before reading counts: both `library.tsv` must hold 414 packages with `diffobj`.

### Re-send result (run 46339654835: success)

- Library check, before reading counts: `shard-base-1/library.tsv` and `shard-head-1/library.tsv` each hold **414 packages, with `diffobj`**.
- `test-workflow-trx-declarations.R`: base 313/31/0/0, head 313/31/0/0 (= the record of train 37), **same**. `test-utils-test-mode.R`: base 60/0/0/0, head 60/0/0/0 (= the record), **same**. Compare: same 2, nothing else. Tables: `merge-train-20261130b-resend-compare.tsv`, `-resend-tests-base.tsv`, `-resend-tests-head.tsv`.
- **Both files are recorded `same`.** The first base results of run 46330558817 (221/0/2 and 58/0/1) are kept above as an **instrument miss**: cause, the install fault of the job `tests base 11` (library without `diffobj` 0.3.8); the file's own failing expectations needed `diffobj` to print their diffs. No file result was changed to make this pass.
- **Final base-versus-head of the checkpoint, after the re-send:** 542 files; same 533, count-changed 3, message-changed 3 (`test-prot-norm-core.R`, `test-gui-entry-proteomics.R`, `test-workflow-omics-binding-steps.R`), new-failure 1, only-on-head 2, fixed 0. Every non-same row is declared, WAIT or accepted (below).

### The unpredicted verdict `test-workflow-omics-binding-steps.R`, as accepted by the coordinator on the auditor's ruling

Train 40's full suite showed `tests/testthat/test-workflow-omics-binding-steps.R` message-changed at an unchanged count (57 passed, 2 failed on both sides). The KIT-094 snapshot `tests/testthat/fixtures/kit094-characterisation.rds` stores `workflowRecordReportSources`, and KIT-280 adds its declared report variable `threshold_values_rule` there (ticket 4.3). The compared list therefore holds 54 entries, where staging held 53 (KIT-217's two) and the snapshot 51. This stored reference was missing from KIT-280's section 6 and is declared late. It is not edited and waits for the end-of-project re-record (VAL-181, VAL-189; precedents VAL-259, VAL-320, VAL-338, VAL-363).

The file's second standing failing expectation (the records part): its message is **identical on base and head** (the two failure entries in `failures-base.txt` and `failures.txt`; the first differs only by the added `threshold_values_rule` lines and `actual` length 53 to 54; the second is byte-identical, 14,246 characters on both sides).

### Cost, final

First run 1,899.18 job-minutes = 126.61 core-hours; re-send 25.08 job-minutes = 1.67 core-hours (ceiling 4.0). **Total 128.28 core-hours** of 149.85 (the train's 145.85 plus 4.0). Of the 130.6 stated, 98 %.

### Closing (replaces the one above)

Run 46330558817 is the full-suite checkpoint (KIT-228 closes on it, with the re-send 46339654835 for the two files of the instrument miss). KIT-277 and KIT-280 match their predictions. The train is ready to land when the coordinator has no further item. At landing fill `VAL-417`, `VAL-418`, `VAL-419` and the merge of `merge-train-20261130b` (head e0cf81cb) into `v0.9-staging` on 2026-11-30.

## Merge record (coordinator)

Landed on `v0.9-staging` on 2026-11-30 by `git merge --no-ff origin/merge-train-20261130b` (head e0cf81cb) onto 88247053 (staging had gained KIT-282's workflow change and ledger rows VAL-412 to VAL-416 since the train's base 18c9b0e8; none of them touches `R/`, `tests/`, `inst/` or `man/`). The ledger was resolved by keeping staging's rows and inserting the train's three rows after VAL-416: KIT-277 as VAL-417, KIT-280's two rows as VAL-418 and VAL-419. The staged changes outside `docs/` were exactly the train's 32 files (2,666 insertions, 98 deletions). Full-suite run 46330558817 (542 files a side, R CMD check identical), with the two files of the one job whose library lacked `diffobj` re-sent once in run 46339654835 (both `same`): every head count as predicted; the one verdict not predicted (`test-workflow-omics-binding-steps.R`, message-changed at 57 passed and 2 failed on both sides) accepted as a consequence of KIT-280 declared late, on its auditor's ruling; the stored snapshot `tests/testthat/fixtures/kit094-characterisation.rds` is not edited. 128.28 core-hours of a 149.85 ceiling. This run is the full-suite checkpoint that closes KIT-228 (merge train 39, VAL-411).
