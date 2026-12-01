# KIT-285: the state and the merge conditions (written while the work is in progress)

Not the final outcome (no lanes, no memory run, no comparison yet). This file holds what must be true before the port merges.

## Merge conditions
1. **fast_duckdb.** kit-285 pins a pull-request branch commit of fast_duckdb (`DESCRIPTION` Remotes and `INTERNAL_REMOTES` in `packaging/r/install-library.R`,
   the same commit). Before the port merges to MultiScholaR's staging, pull request #1 of APAF-bioinformatics/fast_duckdb must be merged to its main (the co-author's
   review) and the pin moved to that merged commit. **The evidence carries over only if the new pin's `fastduckdb/` tree equals the evidence pin's tree** (the VAL-442
   precedent): compare `git rev-parse <commit>:fastduckdb` of the two commits; a difference in `query.c`, `config.R` or `R/query.R` voids dispatches (a), (b) and (d).
   One library build on both platforms at the moved pin then confirms it (as run 46380820892 did at VAL-442). The co-author's review should start before dispatch (d).
2. **The Windows-only test entry.** `src/kit285_x87_win.c`, its registration in `src/init.c`, its `Makevars` lines and the check that depends on it (the forced 53-bit run in
   `packaging/verify/check-dia-query.R` and `check-internal.R`) are REMOVED TOGETHER in one commit before the merge to staging (decision K285I-07: the shipped package carries
   no routine that changes R's precision control on request). Dispatch (b) is the record that the guard works. Until then `tests/testthat/test-workflow-saved-installed.R`
   (which expects exactly the six routines `workflow_reclaim_pages`, `workflow_release_file_pages`, `workflow_allocator_snapshot` and the three `workflow_dia_ordered_*`) would
   find a seventh, `kit285_x87`, if it were run on Windows; the Windows job runs no testthat file, so nothing fails meanwhile. The prepared removal is
   `x87-removal.patch` in this folder (not applied).
3. **Two guarded workflow changes**, not one as the ticket ruled: `a6c398033` (Windows internal build required, DIA lanes, labels) and the memory step (opt-in input, 55-minute
   timeout, no upload). Both pass the KIT-284 runner-substitution simulation and fail all 23 tampered variants (`simulate-runner-guard*.output.txt`); the first had its
   real-runner plan run in dispatch (a) (run 46384779375); the second has it in dispatch (b).
4. Probe: removed, commit `e88da4647` (p1-record.md).

## What the new tests test (K285I-12)
`tests/testthat/test-kit285-windows-dia-gate.R`: tests 1, 2 and 5 are behaviour tests (pure functions; `native_platform` parsed from `src/build_dia_rsum.R`); tests 3 and 4 are mock
control-flow tests. On the old tree tests 1 to 4 fail because the functions `diaNativePlatform` and `diaQueryLibsFolder` are absent, test 5 fails by value (no `native_platform`
definition in the script). The per-platform manifest look-ups themselves are shown by Windows runs only (dispatch (a): admitted). No test of this ticket has been run locally.

## Stated limit of dispatch (d) (accepted by the coordinator, 2026-11-30)
The GUI-entry DIA lanes (`prot_dia`, `prot_dia_limpa`) print their record leaves (`FPRINT ... LEAF` lines) and are compared across platforms by `packaging/verify/compare-platforms.py`. The three e2e DIA
lanes (`proteomics-dia`, `proteomics-dia-limpa`, `proteomics-enrichment`) print no per-value lines (that would need a third guarded workflow change, not made): they are compared by their pass counts only.

## fast_duckdb CI
CI run 46389700860 on `d4e7c4e0` (the README commit): build and tests passed on ubuntu-24.04 and windows-2025.

## The exactness oracle and the guard's claim (coordinator's rulings, 2026-11-30; the ticket's 6.2 text)
- **Oracle.** The discriminating groups of D1 (200,000 groups; group g holds 2^53 first by order, then n = 2, 4, 6 or 8 ones, then zeros) have an analytically known result, 2^53 + n (9007199254740994, 9007199254740996, 9007199254740998,
  9007199254741000), which a 53-bit accumulation cannot produce: P1's planted 53-bit fault (run 46374380392) gave 2^53 for all 200,000 groups. D1 asserts equality with those exact values AND with R's `sum()`. "Bit-equal to R's `sum()`" is not the
  sole oracle: right after the main thread's x87 word was forced to 0x027f, R's own `sum(c(2^53, 1, 1))` still gave 9007199254740994 in this build (run 46392734665); why is not established, recorded as such. The route-level evidence is D2: on a real
  synthetic store (S1, 8,960 rows), the native rollup's output pages equal the R reference rollup's (`623ffe202b1a2df3`; run 46389888150), with the sample filter's physical and legacy modes identical too and no temporary file left.
- **Outcome B (run 46392734665).** Opening the query scope restores 64-bit x87 precision on the calling thread, and the query path does so again (forced words 0x027f before the query read 0x037f after it). Claim: "DuckDB's threads and R's main thread
  run at 64-bit precision; the guard verifies this in every callback and refuses otherwise; it has not been observed correcting a lowered thread". The guard stays in the provider's wrappers. P1: 8 DuckDB threads (7 workers) were at 64 bits on entry.
- **Step 1 / P1 text for the ticket's 6.2:** run 46374380392, `kit-285` at `8ea26a84`, VALID; 77 of 77 names exported by `duckdb.dll` (31 the provider's, 54 the query library's), planted absent name reported missing; R's main thread 0x037f;
  unmitigated callback gave 2^53 + n on 8 threads (7 non-main), the planted 53-bit fault gave 2^53; S-1 and S-8 did not fire; probe removed in `e88da4647`; 0.95 core-hours.
- **The instrument-run account of (b).** Runs 46389888150 (D1 forced check could not plant: an invalid assumption), 46392734665 (the diagnostic; and a variable-name fault of mine in `measure.R`) and 46395467895 (a syntax fault of mine in
  `check-internal.R`: an `if (is_windows) {` opened twice, one `}` short; no result) are the three instrument runs of VAL-54 for (b); the last failure was a syntax error, the class `packaging/verify/parse-gate.py` now catches on the laptop and the first lines of
  `check-internal.R` catch on the runner (an R `parse()` of every script before any check runs).

## Update 2026-12-01: fast_duckdb pull request #1 merged; the x87 test entry removed; the re-pin
- fast_duckdb main is `b757f1001818f86fb04dc546af6acc1f9d3b34e6` (a merge commit of `kit-285-windows` at `d4e7c4e0` into the co-author's main `d75cf965`, which added the 0.2.1 release and the citation files). Compared with `d4e7c4e0`, the merged tree differs only in `.gitignore`, `.zenodo.json`, `CITATION.cff`, `README.md` (one line),
  `fastduckdb/DESCRIPTION` (version 0.2.1.9000), `fastduckdb/NEWS.md`, `references.md` and `scripts/zenodo_deposit.py` (read by `git diff --stat d4e7c4e0 origin/main`); under `fastduckdb/` nothing but DESCRIPTION and NEWS.md differs: `R/`, `src/`, `tests/` and `tools/` are identical. The tree ids differ (`c23e7b77...` against `db9e1e78...`) because of those two files, so the VAL-442 rule (equal `fastduckdb/` tree ids) is met in substance, not literally;
  the auditor rules whether it keeps the evidence of dispatches (a), (b) and the memory runs standing.
- Version string: `DESCRIPTION` declares `fastduckdb (>= 0.2.0)`, satisfied by 0.2.1.9000; nothing in R, packaging, tests or the workflows compares the fastduckdb version string; `packaging/multischolar.lock.json` holds a stale fastduckdb entry (0.2.0, a local source, the pre-port remote) that the internal-package install does not read (the runs installed 0.2.1 under it). The pin is the commit, in `DESCRIPTION` Remotes and `INTERNAL_REMOTES` (the same sha).
- The Windows-only test entry (`src/kit285_x87_win.c`, its registration, Makevars lines and the forced-53 check) is removed in its own commit; the forced observation stays recorded (dispatch (b), outcome B). `x87-removal.patch` is superseded.

## K286-48 ruling (the auditor's read of stage-full (d), 2026-12-01) and what (d)'s logs show without a run
- **Re-pin identity.** fast_duckdb `b757f100:fastduckdb` (tree `c23e7b77`) differs from `d4e7c4e0:fastduckdb` (tree `db9e1e78`) only in `DESCRIPTION` (Version 0.2.1 to 0.2.1.9000) and `NEWS.md`; the subtrees `R/` (`dcba9f32`), `src/` (`14fb0809`), `tests/` (`a5b8e21a`), `tools/` (`f2a3fbc2`) and `inst/` (`00cb34a5`) are byte-identical. fast_limpa_dpc: `1e0c919a^{tree}` = `0ad8c527^{tree}` = `96ea6f49`, tree-identical.
  Identical in code, tests, tools and inst; the package version string and the NEWS differ. Nothing reads fastduckdb's version; `DESCRIPTION` is hashed into the writer capability's and the query manifest's `source_sha256`, so MultiScholaR's build-bound binding and `identity$software` change: those are the build-bound identity strings that the exactness contract excludes.
  K286-48 is met in substance; KIT-286's series stands (the auditor's ruling; the coordinator adds it to DISPATCH-STATE and KIT-286). The content check is repeated at KIT-285's final merge, on KIT-285's own delta (blob by blob or merge-base form), not a raw diff since an older commit.
- **Session-summary leaves (read from run 46563474111's logs).** The two differing session-summary leaves per lane are texts over the recorder's 200-character limit (so printed as a digest and a length): Windows 341 against 272 (`prot_dia`) and 371 against 296 (`prot_dia_limpa`) characters. The Windows text is 69 and 75 characters longer, the size of runner paths: a masking effect (a Windows path that escaped `guiEntryMask`) is the leading explanation, not established until the text is printed.
- **The "+2" Windows discrete differences per lane** are the same output: every one of the nine Windows lanes shows `outputs ... session_summary` (2 discrete) that no Linux lane shows (Linux ubuntu-22.04 against Windows, `Group-Object` lists of the lanes step, compared by lane, field, key and kind: 9 keys differ in count, all of this kind; no other count differs among the common keys).
- **Normalisation durations on Windows (from the e2e lane totals, no per-step timing is printed):** `proteomics-dia` 273.7 s, `proteomics-dia-limpa` 272.7 s, `proteomics-enrichment` 733 s (two sessions, the second not finished) against 245, 257 and 508 s on Linux. No app-log tail was printed at the failure (the e2e step prints the summary table and the failure messages only). So the existing logs do not separate slowness from a hang; the diagnostic send adds the observation.

## 4(b): Linux at the port commit against Linux at its staging base (run-tests, the same script and environment)
`run-lanes.R` on all ten GUI-entry lanes in run-tests (ubuntu-22.04, reference BLAS, the installed package): before = staging `6ecd3a53` (run 46584241628), after = the port `a9a40a47` (run 46588489891), 20 minutes each, about 1.4 core-hours each (the two requests together: expected 2 to 4, ceiling 8).
The lists of differences from the stored oracles are identical: 1,751 rows in each, in 218 groups (lane, step, field, key, kind, and the runner and oracle values, digests included): **every group equal in key, count and value; none differs**. So the port changes no lane-level Linux output
(the digest differences against the laptop oracles come from staging's own changes since 25 November, as run 46563474111's non-DIA lanes showed). One group appeared only in the distributable run (`prot_dia_limpa`, a `da_proteins_...long_annot.tsv` digest, 6 rows) and not in run-tests' base: a difference of the environment (the bundle against run-tests' library), absent when both sides run in run-tests.
Together with 7a (identical to M1 at S3, S5, F3, F5) and the unchanged Linux code path, A4 is closed at the lane level.

## State after the repair send (run 46623571938, 2026-12-01)
- The Windows enrichment hang: a missed KIT-052 call site, repaired (`publishDIAReferenceCorrelation` draws in a short folder), test failing first on Linux, then passing; the Windows lane passes 98.
- D-1: the rollup's `writeBin` sha256 is equal across Windows, ubuntu-22.04 and ubuntu-24.04 for both DIA lanes (contract item 1 met on the DIA lanes' inputs).
- `ruv_covariates`: outcome A, the largest relative difference 6.58e-10 (inside 1e-6); the 9 differing digests are that state's, a rounding-boundary effect.
- The session-summary masking effect is fixed (Windows only); the "+2" differences are gone.
- Remaining before merge: the Windows and Linux lanes' differences from the stored laptop oracles (staging's drift; the end-of-project re-record); a final merge of staging into kit-285 and the K286-48 content check on KIT-285's own delta; the NEWS line is in; the ledger row; the owner's items (RUV factors' digest wording is not needed: outcome A; the guard sentence; the local-disk limit wording; the claim wording); the owner's word, then the merge.

## Final merge of staging and K286-48 content check on KIT-285's own delta (2026-12-01)
Merged origin/v0.9-staging 54719afbe into kit-285 (merge commit 9656b2a92); no conflicts, no ledger conflict markers. Own delta checked blob by blob against staging and the audited tree 58780472:
- Equal to staging's blobs: `src/Makevars`, `src/init.c` (the test entry is gone; `src/kit285_x87_win.c` does not exist).
- Equal to the audited blobs (58780472): `R/utils_workflow_dia_relational_rollup.R` (6e4f671f), `R/utils_workflow_saved_table_codec.R` (c93c0b4f), `configure.win` (284b9335), `src/build_dia_rsum.R` (436cee8e), `src/workflow_dia_exact_sum.c` (35d97d96).
- Differs from staging in one pin (fast_duckdb, `a3c31a3c` to `b757f100`) in two files (DESCRIPTION, `packaging/r/install-library.R`); fast_limpa_dpc `1e0c919a` is staging's own pin, unchanged. Tree ids (the auditor's re-comparison): fastduckdb `b757f100:fastduckdb` = `c23e7b77`, whose `R/`, `src/`, `tests/`, `tools/` and `inst/` subtrees are `dcba9f32`, `14fb0809`, `a5b8e21a`, `f2a3fbc2` and `00cb34a5`, equal to those of the evidence pin `d4e7c4e0` (only DESCRIPTION and NEWS.md differ, as ruled); fast_limpa_dpc `1e0c919a` tree `96ea6f49` = that of `0ad8c527`.
- Own delta beyond those files: `R/utils_workflow_dia_products.R` (the repair), NEWS.md, the workflow file, the verification scripts, the test helpers and tests listed in this record, and records; nothing else in R/ or src/ differs from staging.
Ledger placeholder row: VAL-478.

## Closure of the implementation audit's record items (2026-12-02)

**R-01 (the lanes-step drift between (d) and the repair send).** From the committed logs, no run. The ubuntu-22.04 job's lanes tables (the per-lane summary, "differences by lane, step count and kind", and "states and artifacts that differ", 407 lines) of run 46563474111 (d, `a9a40a47`) and run 46623571938 (d3, `cf04692e`) were extracted and compared line by line: **zero differences**. Every lane has the same counts of discrete and digest differences from its stored oracle in both runs. So the staging merges between them (KIT-294, VAL-469, VAL-470) and the repair changed no lane-against-oracle difference on ubuntu-22.04; there is nothing to attribute and no unexplained delta. Windows `trx_screen`: it is the one lane Windows does not compare. In both (d) and d3 it ends with 1 error after 3 seconds and no record (`shiny.destroyed.error: Can't access reactive ...; its module session has been destroyed`), where Linux passes 16 expectations in each of its runs with 13 steps differing from the oracle by 87 discrete and 119 digest differences. The same error was recorded in KIT-134's first Windows run (44195739758) and is KIT-237's known row K7 (the GUI-entry lane under `testServer`; its browser lane passes); it is unrelated to DIA and to this branch, and Windows' `trx_screen` therefore stays uncompared.

**R-02 (sequencing).** The repair send (run 46623571938, 2026-12-01 10:08 UTC) was dispatched before the base-against-head run with the dependents (run 46612313676, created 09:01, finished 10:16) had been read, although `dispatch-d3-predictions.md` says it "is read before this send". At send time `test-kit266-limpa-combined-qc-figure.R` had no head result (timeout on head, result on base); it resolved afterwards as shard load (run 46625138936: 210 passed on both sides). No result was hidden or retried; nothing is invalidated; the risk taken was 18.1 core-hours on a head not yet read. The 11 files of run 46612313676: `test-workflow-figure-paths.R` (184/1 to 185/0), `test-kit206-prot-norm-export-guard.R`, `test-kit225-prot-norm-reset-source.R`, `test-kit247-design-resave.R` (timeout on both sides, **still unresolved**; the merge checkpoint gives it a result), `test-kit248-correlation-skip-record.R`, `test-kit254-omics-correlation-skip.R`, `test-kit257-norm-own-files.R`, `test-kit259-pearson-histogram-figure-failure.R`, `test-kit266-limpa-combined-qc-figure.R`, `test-kit273-limpa-ruv-delivery.R`, `test-kit280-prot-threshold-values.R`; the others unchanged between base and head. `runDIAReferenceCorrelation` has 19 calling test files; the full suite at the checkpoint covers them.

**R-03 (diagnostic tooling at merge; the coordinator's ruling: keep all, as sent, because the evidence is bound to that code).**
| Item | Decision | Reason | Default |
|---|---|---|---|
| enrichment lane's normalisation wait at 900 s with `observe = TRUE` (`test-e2e-proteomics-enrichment.R:95`; was 240 s) | keep | the repair send's 98 passed was measured with it | on: a hang would fail after 15 minutes |
| `options(multischolar.e2e.diag_roots = ...)` set by that test (`:62`) | keep | feeds the observation files | on, in that test only |
| `run-e2e.R` observation column | keep | the e2e records carry it | on |
| DIAG lines (`helper-gui-entry.R`, written to `records/<lane>.diag`, printed by `run-lanes.R`) | keep | the recorder code the evidence was taken with | on |
| ROLLUP lines | keep | contract item 1's evidence on every stage-full run | on |
| workflow change 1: Windows internal build `required`, the DIA lanes, labels | keep | the shipped Windows check | on |
| workflow change 2: `k285_memory` input (the memory step, 55-minute timeout, no upload) | keep | the memory table's instrument | off (`default: false`) |
| workflow change 3: `k285_e2e_only` input (enrichment lane alone, `E2EDIAG` printing, no upload) | keep | the hang diagnosis's instrument | off (`default: false`) |
A11 names all three guarded workflow changes; each passes the runner-substitution simulation with all 23 tampered variants failing (`simulate-runner-guard.output.txt`, `-memory-step`, `-e2e-only`), and each ran once on a real runner (runs 46384779375 and later, 46402861655, 46601191430).

## Merge checkpoint, run 1 (run-tests 46653774543, 2026-12-01 13:11 to 14:31 UTC; package commit 25d118f8, head only, 20 shards)
Cost 911 job-minutes = 60.7 core-hours (expected 62, ceiling 70). **Instrument failure, not a result:** shard 11's library install failed (`nanoarrow 0.9.0: no source at cran.r-project.org` for the tarball and the archive path), so its 27 files have no result (status `crashed`: "the shard job that held this file failed or was cancelled"). The other 521 files ran: 485 ok, 36 failed (their failures equal train 40's known failures, except the four below), no timeout, `test-kit247-design-resave.R` ok. Per-file table: `checkpoint-run1-tests-head.tsv`; differences from the predictions: `checkpoint-run1-vs-predictions.tsv`.
Head results that differ from the prediction (outside the crashed shard): `test-kit276-ruv-superseded.R` (new since train 40) 228 passed, 1 failed; `test-omic-norm-module.R` 581/58 against 583/56; `test-prot-norm-core.R` 1,483/379 against 1,543/319; `test-trx-publication.R` 101/82 against 92/82 (more passes, same failures; its test file changed). Changed test files with more passes only: `test-workflow-figure-paths.R` 185 (the repair test), `test-workflow-integration-input.R` 241.
Next: one request for the 27 files without a result and these four, base 54719afb against head, 3 shards per side (instrument defect: the 27 files are rerun once; no result existed).

## Merge checkpoint, rerun (run-tests 46669022990, base 54719afb against head cf210a64, 3 shards per side, 31 files; success)
Cost 242 job-minutes = 16.1 core-hours (expected 17, ceiling 25). **Checkpoint total 76.8 core-hours of 90** (run 1: 60.7). The first send of this request (46668782254) was refused at the plan step (requested_by over 300 characters; no test ran). The install of shard 11 did not fail again. Per-file table for all 31 files: `checkpoint-rerun-table.tsv` (compare verdicts: `checkpoint-rerun-compare.tsv`).
- **(a) equal on base and head, passing: 24 files**, including 21 of the 27 files without a result in run 1.
- **(c) failing on both, equal counts: 6 files**, a staging finding, not KIT-285's: `test-dia-limpa-ruv-rules.R` 333/1, `test-gui-entry-proteomics.R` 79/114, `test-omic-norm-module.R` 581/58, `test-prot-norm-core.R` 1,483/379, `test-trx-publication.R` 101/82, `test-workflow-perf101-diagnostic.R` 12 passed, 1 error. `test-prot-norm-core.R` and `test-omic-norm-module.R` reproduce on base exactly, so their differences from train 40's counts (60 and 2 more failures) are staging's own drift since train 40, not KIT-285's.
- **(b) failing on head only: 1 file, `test-kit276-ruv-superseded.R`** (new since train 40): base 229/0 ok, head 228/1 failed, and the same on head in run 1 (2 of 2 on head, 1 of 1 on base). The failing expectation is in T8f: after Skip RUV and the Summary's refresh, `newest$ruv_optimization_result` is a list where NULL is expected. The log line shows base: `archive_ruv_mode=none archive_sweep_present=FALSE`; head: `archive_ruv_mode=covariates archive_sweep_present=TRUE`; one new archive on both sides. The test takes the "newest" archive as the last of the sorted names (`k276NewestArchive`) and calls `publishDIAReferenceCorrelation` (the function KIT-285 repaired) in its fixture (line 142). The cause is not established: either the repaired publication changes what the refresh writes (KIT-285's), or the archive order by name depends on timing (same-second names). No run was spent on it; it is KIT-285's until shown otherwise.
