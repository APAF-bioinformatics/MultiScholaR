# Merge train 41 of 2026-11-30: KIT-276 (the limpa route's analysis record and Skip RUV)

**Not stacked.** Branched from `origin/v0.9-staging` at `e61a094d5b3f52da3c3b69d21cb526ba8bc1a91e` (train 40 landed: KIT-277 = VAL-417, KIT-280 = VAL-418 and VAL-419). Branch `merge-train-20261130c`, worktree `/home/doktersmol/Projects/APAF/MultiScholaR-train41`.

## Train

| Order | Ticket | Branch head | Merge commit | Ledger row | Audit |
|---|---|---|---|---|---|
| 1 | KIT-276 | `origin/kit-276` 6e0e3bb5 | `8dfb88b4` | `VAL-427` | AUDIT-KIT-276-impl-20261126, "Final closure check (2026-11-30)": MERGE (its point 6 is the specification) |

### Conflicts

`git merge --no-ff origin/kit-276` conflicted in `NEWS.md` and `docs/methods-decision-ledger.md` only; `R/utils_workflow_dia_sessions.R`, `R/mod_prot_norm_workflow_helpers.R` and `R/utils_workflow_analysis_record.R` auto-merged. NEWS: staging's bullets kept, KIT-276's bullet added after KIT-277's under the one unreleased heading. Ledger: staging's rows kept whole (to VAL-419); the branch's row added after VAL-419 as `VAL-427`; the ledger diff against staging is one added line.

### The merged `refreshDIANativeSummaryArchive` (read at `R/utils_workflow_dia_sessions.R:1802` on the train branch)

All four pieces are present, in this order:
1. KIT-216's run branch (`:1816-1819`): `run <- resolveDIARuvRunDescription(manager)`; `if (!is.null(run$ruv_mode)) { metadata$ruv_mode <- run$ruv_mode; metadata$ruv_applied <- !run$ruv_mode %in% c("skip", "none") }`.
2. KIT-276's no-RUV branch (`:1820-1827`): `else if (!is.null(diaLimpaNoRuvMode(manager))) { metadata$ruv_mode <- "none"; metadata$ruv_applied <- FALSE; metadata["ruv_k"] <- list(NULL); metadata["ruv_optimization_result"] <- list(NULL) }` (both `list(NULL)` lines).
3. The method, history, DA-parameter, timestamp and template lines, then KIT-277's loop (`:1839`): `for (field in c("aa_seq_tbl_final", "uniprot_dat_cln")) metadata[field] <- list(workflow[[field]])`, before `runDIANativeSessionExport(manager, metadata, source_dir, ...)`.
4. In its `prepare_outputs`, after `saveProtNormExportMetadataFiles(metadata, source_dir, strict = TRUE)`: KIT-277's `for (field in c("aa_seq_tbl_final", "uniprot_dat_cln")) { value <- metadata[[field]]; if (is.data.frame(value) && nrow(value) > 0L) saveRDS(value, file.path(source_dir, paste0(field, ".RDS"))) }`, then the summary text.

Nothing is missing or reordered.

## Scope (101 files) and how it was derived

The ticket's 21-name grep (KIT-276.md, "Regression scope (R2)"), run as `git grep -lE "<the 21 names>" <tree> -- tests/testthat ':!tests/testthat/helper-*' ':!data/benchmark'`: **100 files at staging e61a094d** (the auditor's count at train 40's head) and **101 on the train head** (plus `test-kit276-ruv-superseded.R`, the only new match). The list is the head's output; it includes the ten transcriptomics files (so `MULTISCHOLAR_TRX_MANIFEST_NOTE=1`), `test-kit247-design-resave.R`, `test-kit266-limpa-combined-qc-figure.R`, `test-kit277-resave-carried-through.R`, `test-kit280-prot-threshold-values.R` and `test-prot-norm-core.R`; no GUI-entry file. `test-omics-module-globals.R` is not required (no changed file matches the omics pattern).

## Predictions (`merge-train-20261130c-predictions.tsv`, every file)

Base = train 40's head table (the full suite at staging e61a094d, with its re-send for the two files). Head `same` except: `test-kit276-ruv-superseded.R` only-on-head 228/0/0/0; `test-workflow-integration-input.R` count-changed 240/0 to 241/0 (train 40's base count is 240/0/0/0, as the audit says). `test-kit216-prot-session-after-enrichment.R` 152/0/0/1, `test-kit206-prot-norm-export-guard.R` 116/0, `test-workflow-native-session.R` 734/0/0/2 `same`; KIT-277's and KIT-280's files as at train 40's head (252/0/0/1; 149/0; `test-kit247-design-resave.R` 190/0; `test-prot-norm-core.R` 1543/319); R CMD check identical.

## Plan and ceiling (stated before sending)

Settings: 4 shards per side, `file_timeout_minutes` 45, `file_timeouts` 120 for `test-kit247-design-resave.R`, 90 for `test-kit266-limpa-combined-qc-figure.R`, 60 for `test-kit277-resave-carried-through.R` and `test-prot-norm-core.R`; env TRX note; check true; blas reference. Files are dealt by position, greedy by the longest committed seconds of trains 39 and 40 (kit247 about 68 min in one shard; every shard about 137 test minutes, about 147 job minutes of 300).
Plan: test minutes 550.1 (head) + 535.1 (base, without the new file) + setup 8 x 10 + checks about 26 + plan and results 2 = **1,193 job-minutes = 79.5 core-hours**. Ceiling x 1.25 = **99.4 core-hours: over 80, so the request is held for the coordinator** (the sum of the files' own times is 1,085 minutes whatever the shard count; fewer shards cannot bring it under 74).

**Ceiling approved by the coordinator: 99.4 core-hours** (plan 79.5). **Staging commit the train was built on: `e61a094d5b3f52da3c3b69d21cb526ba8bc1a91e`** (since then staging has gained ledger rows only, and a workflow-only fix of KIT-282 is expected; neither changes the package code of the base).

## Run

**Run id 46342008624** (`run-tests train41-57cb025c`), request `.github/run-tests/requests/train41-57cb025c.json` (pushed as 676c3c91b). Package commit `57cb025c2461743f6cb059c23e4e06e9d9f89ed1` (the merge `8dfb88b4` plus the record and predictions; `docs/` only on top), base `e61a094d5b3f52da3c3b69d21cb526ba8bc1a91e`. One watch. Before any count is read: every shard's `library.tsv` must hold the same package count on both sides (414 with `diffobj`); a job that differs is an instrument fault and its files are re-sent once.

## Result

Run **46342008624**: success (13 jobs; none failed; `scripts` skipped); no timeout, no crash, nothing withheld; one watch; no file re-sent.

**Library check, before any count was read:** the `library.tsv` of all 8 shard jobs (`shard-base-1..4`, `shard-head-1..4`) holds **414 packages with `diffobj`**; no package or version differs between any two of them. No instrument fault.

- Head: 101 files, passed 25,840, failed 741, errors 3, skipped 93; ok 84, failed 17.
- Base: 101 files (1 absent), passed 25,611, failed 741, errors 3, skipped 93; ok 83, failed 17.
- Base versus head: **same 99, count-changed 1, only-on-head 1**; new-failure 0, message-changed 0, fixed 0. Clean under the rule.
- **Every base and head count and every verdict equals the prediction (0 differences in 101 files).**

| File | Predicted | Got (base, head) | Verdict |
|---|---|---|---|
| test-kit276-ruv-superseded.R | only-on-head 228/0/0/0 | absent, 228/0/0/0 | only-on-head |
| test-workflow-integration-input.R | count-changed 240/0 to 241/0 | 240/0, 241/0 | count-changed |
| test-kit216-prot-session-after-enrichment.R | same 152/0/0/1 | same both sides | same |
| test-kit206-prot-norm-export-guard.R | same 116/0 | same both sides | same |
| test-workflow-native-session.R | same 734/0/0/2 | same both sides | same |
| test-kit277-resave-carried-through.R, test-kit280-prot-threshold-values.R, test-kit247-design-resave.R, test-prot-norm-core.R | as at train 40's head | 252/0/0/1, 149/0, 190/0, 1543/319 on both sides | same |
| the other 94 files | same | same | same |
| R CMD check | identical | base and head 0 ERROR, 3 WARNING, 3 NOTE; 6 findings; none only on head, none only on base | identical |

Tables beside this file: `merge-train-20261130c-compare.tsv`, `-check-compare.txt`, `-tests-head.tsv`, `-tests-base.tsv`.

## Cost

**1,187.83 job-minutes = 79.19 core-hours** (core-hours = job-minutes x 4 / 60), summed from the jobs API (skipped `scripts` excluded). Plan 79.5; approved ceiling 99.4: 80 %. Longest shard `tests head 4`, 168 job-minutes of 300.

## Closing

KIT-276 is green on the merged tree against every prediction, including the KIT-277 and KIT-280 files at train 40's values. The train is ready to land. At landing the coordinator fills `VAL-427` and `8dfb88b4`.

## Merge record (coordinator)

Landed on `v0.9-staging` on 2026-11-30 as one merge commit of `origin/merge-train-20261130c` (9287761e) into staging 9538733f. Staging had moved since the train's base e61a094d only in `.github/workflows/distributable.yml` and files under `docs/` (KIT-237's journey stage, KIT-284's upload, ledger rows VAL-420 to VAL-426): no file under `R/`, `tests/`, `src/` or the package metadata, so the train's test comparison (run-tests 46342008624) holds for the landed tree. The only conflict was the ledger; it was resolved by taking staging's ledger and adding KIT-276's row as VAL-427 after VAL-426, with its date and status filled. `<train-merge-commit>` above is 8dfb88b4, the train's merge of `origin/kit-276`.
