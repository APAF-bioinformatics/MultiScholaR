# Merge train 40 of 2026-11-30: KIT-277 (a changed design is carried through) and KIT-280 (rule B and the flag in the proteomics missing-value filter); the full-suite checkpoint

**Not stacked.** Branched from `origin/v0.9-staging` at `18c9b0e85e40735b816321257e9848e1b5fcf951` (train 39 landed: KIT-228 = VAL-411). Branch `merge-train-20261130b`, worktree `/home/doktersmol/Projects/APAF/MultiScholaR-train40`.
This is the programme's owed full-suite checkpoint; it is also the run on which KIT-228 closes (its record said so).

## Train

| Order | Ticket | Branch head | Merge commit | Ledger rows | Audit |
|---|---|---|---|---|---|
| 1 | KIT-277 | `origin/kit-277` a9bba21c | `<train-merge-commit>` (the two merges are separate commits on the train branch) | `VAL-<merge-277>` | AUDIT-KIT-277-impl-20261130: MERGE AFTER; repairs done (sections B, G, finding I10) |
| 2 | KIT-280 | `origin/kit-280` 53ad2222 | as above | `VAL-<merge-280>` and `VAL-<merge-280b>` (the branch carries two rows: the ticket's, and the correction of VAL-142 (2) and VAL-149) | AUDIT-KIT-280-impl-20261130: MERGE AFTER; record items done (section "Merge train", finding I07) |

Head bound by the run: `64c81bd277e8aafd7283f87c39a9ac06dc0b4abf` (the second merge plus the predictions file; later commits are under `docs/` only).

### Conflicts

- `git merge --no-ff origin/kit-277`: conflicts in `docs/methods-decision-ledger.md` and `NEWS.md` only. NEWS: staging's KIT-219 bullet and the KIT-277 bullet both kept under the one unreleased heading. Ledger: staging's rows kept whole; the branch's row added after VAL-411 as `VAL-<merge-277>`.
- `git merge --no-ff origin/kit-280`: conflict in `docs/methods-decision-ledger.md` only (NEWS, the templates and `R/utils_workflow_dia_da.R`, which both tickets change, merged without conflict). Its two rows added after the KIT-277 row as `VAL-<merge-280>` and `VAL-<merge-280b>`.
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
