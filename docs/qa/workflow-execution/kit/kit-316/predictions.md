# KIT-316 predictions

This file holds the engineering predictions (what each test request is expected to show). The validation predictions of ticket section 5 (cells, seeds, marks, the three derivations, the evidence table) are **not frozen here yet**: ticket 5.1 allows that only after the cell and seed tables of KIT-313 and KIT-314 are committed on their branches, and KIT-314 has committed none (inventory, top table). No simulator or public request is sent before they are added to this file in a commit of their own.

## E1. Sequence A, statistics file (committed before the request `kit316-a-newfile-1`)

Request: `tests/testthat/test-kit316-ruv-diagnostics.R`, base `kit-316-base-file` (91d97960 plus only that file) against the head.

| Side | Prediction | Mechanism |
|---|---|---|
| base | the test named "T4 guard" passes; every other test fails with an error | every other test calls a function that base does not define (`ruvDiagnosticScale`, `formatRuvDiagnosticNumber`, `ruvDiagArrangementCounts`, `ruvDiagLabelLevel`, `ruvDiagD1` to `ruvDiagD5`, `ruvDiagTermShare`, `computeRuvDiagnostics`, `ruvDiagWithDeadline`); the guard calls only `estimateRuvFactorCount`, `permuteRuvResidualShares` and `sva::num.sv` without the new argument |
| head | all 25 tests pass, none skipped (`sva`, `ruv` and `edgeR` are installed on the runner) | |

Not predicted with confidence, and what follows if it fails on head: "T4 D3: the previewed overlap is that of the RUV-III kernel's factors" holds the ticket's 3.1 derivation against `computeOmicsRuvAssayFactors` at 1e-8. It was derived by hand and by the plan audit, never run. A failure there is a result about the derivation's scope, reported to the coordinator, and not repaired by loosening the tolerance.

## E2. Dependents of the statistics change (committed before the request)

The only edit of existing code in sequence A's statistics is the optional argument `additional_term` of `estimateRuvFactorCount` and the helper `ruvFactorCountModel` it now calls for the removed model. Prediction: every dependent that calls the estimate is `same` on base and head (`test-ruv-factor-count.R`, `test-kit127-omics-ruv-factors.R`, `test-trx-ruv-designs.R`, `test-prot-ruv-factors-in-model.R`, `test-dia-limpa-ruv-rules.R`, `test-omic-norm-ruv-design.R`), because with the argument NULL the model matrix is built by the same expression and the returned list has the same fields and values.

## E3. D7 and D8, statistics file (committed before the request that carries them)

Seven tests are added to the same file (32 in all): five named "T7 D7" and two named "T8 D8".

| Side | Prediction | Mechanism |
|---|---|---|
| base | all seven fail with an error | each calls a function base does not define (`ruvDiagD7Fits`, `ruvDiagD7`, `ruvDiagOverlapReference`, `ruvDiagD8`, `ruvDiagD8Kernel`) |
| head | all seven pass, none skipped | |

Not predicted with confidence (never run; the laptop runs no R):
- "T8 D8: held-out controls differ ... before and not after": the counts are asserted against `stats::lm` on the same split, which holds whatever the values are; the three plain inequalities (share before at least 0.6, share after at most 0.2, median absolute difference after below a quarter of before) rest on the fixture's construction (one unwanted factor with a group difference of 2 and a within-group standard deviation of 0.5, noise 0.1, 30 controls per half). If one of them fails with the counts equal to the hand computation, the fixture is weaker than designed, and that is a fixture correction, not a change of D8.
- "T7 D7: the overlap ... is exact": the value `sqrt(1.5)` for `limma::contrasts.fit` is the ticket's and was checked by hand for the orthogonal branch of `contrasts.fit`; a limma that takes another branch on this fixture would fail that line only.

A finding made while writing D7 (reported, no prediction rests on it): `limma::contrasts.fit` and `ruvExactContrastsFit` keep a comparison for a feature whose own samples alias a factor with it, because `lm.fit` drops the aliased column for that feature and the comparison's weight on it is 0. D7 therefore counts "can no longer be compared" from its own check of each pattern of measured samples (`ruvDiagEstimable`), and takes every number from the two limma fits as the ticket states.

## E4. The product, the record section, the sentences, the plots and the section (committed before the request)

New file `tests/testthat/test-kit316-ruv-diagnostics-panel.R`, 8 tests; base is `kit-316-base-file` (91d97960 plus only the two test files).

| Side | Prediction | Mechanism |
|---|---|---|
| base | all 8 tests fail | 7 call a function base does not define (`buildRuvDiagnosticsProduct`, `ruvDiagnosticSentences`, `omicNormRuvDiagnosticsSection`) and error; "T9" first fails its count of `diag_` templates (base has none), then errors |
| head | all 8 pass, none skipped | |

Not predicted with confidence (never run):
- "T14 the section ...": the alternative text is read from `shiny::testServer`'s plot output, which draws the plot on the runner's graphics device. A failure to open a device there is an instrument matter of that expectation, not of the alternative text.
- "T9 ... a sentence changes only in its numbers": rests on both fixtures having the same statuses in every diagnostic (the count of patterns is set by hand for that reason) and on the controls' median shift having the same sign in both.
- "T14 every sentence is a template": the third D5 sentence names A as the group in which the controls are lower (20 of the 60 controls are shifted up in B); a fixture whose median shift is not positive fails that line only.

## E5. The action of the lipidomics, metabolomics and transcriptomics routes, the head field, the record section and its replay (committed before the request)

Four tests added to `tests/testthat/test-kit316-ruv-diagnostics-panel.R` (12 in the file); base is `kit-316-base-file` (91d97960 plus only the two test files). Fixture: a synthetic lipidomics store (two assays of 120 features, two groups of six, 70 listed controls per assay measured in every sample), the action run in process through `runWorkflowOmicsPublicationInProcess` and accepted by `acceptRuvDiagnosticsProduct`.

| Side | Prediction | Mechanism |
|---|---|---|
| base | the four new tests fail | "T13 the registered action" fails at its first expectation (`workflowOperationEntry("lipid_ruv_diagnostics")` is not registered on base); "T8 T10 guard" and "T11 the record lists" error at the first request (the operation is unknown to the binding); "T13 a managed session" errors (`requestOmicNormRuvDiagnostics` absent) |
| head | the four pass, none skipped (`sva` is an extra package of the request) | |

Stated before the run, as numbers the tests assert: 70 usable controls in D5 before and after the run (the after stage reads the matrix that entered the RUV step, controls included); D7's pairs equal `ruvDiagD7` called on the uncorrected values with the run's W (1e-12), none of the 140 listed ids among the tested rows; D8 `ok` with 70 usable controls and k = 1; after the run the saved estimate is read and `estimateRuvFactorCount` is never called; with and without the four requests the RUV step's record (state, operation, variant, parameters, outcomes), the corrected tables, the `args` of the RUV state, the DA's record and its tables are identical; a forced deadline of 0.0001 s gives `timed_out` in a completed product, and computing the section again from the record under that deadline reproduces every recorded value and keeps the timeout as a status.

Not predicted with confidence (never run):
- "T8 T10 guard": identity of the record's RUV step between two stores rests on that step's recorded fields holding nothing specific to a store or a time. A field that is (an entity id, a timestamp) fails the comparison as a defect of the test, not of the guard; the correction is to name it and leave it out.
- "T11": the equality of the section computed again with the first one rests on the same store (the state identities are compared too). A whole-journey replay through `replayWorkflowAnalysisRecord` on a prepared copy is not in this file: its call of `replayWorkflowRuvDiagnostics` is one line after the last analysis, and the function it calls is what this test runs.
- "T13 the registered action": `expect_identical(before$assays, direct$assays)` rests on the tables read back from the store holding the doubles the fixture wrote.

Dependents expected to move (to be confirmed by the dependents request, not by this one): the registered-operation lists gain `lipid_ruv_diagnostics`, `metab_ruv_diagnostics` and `trx_ruv_diagnostics` (`test-workflow-operation-registry.R`, `test-workflow-omics-declarations.R`, `test-workflow-trx-declarations.R` where they list a binding's publications); a transcriptomics run under a managed session queues two more requests after its last action and an in-process run makes two more calls (`test-trx-norm-module.R`, where it counts requests with the RUV design gate on).

### E5 addendum (committed before the request): the proteomics action, and D1 for a design of one group

Added before any request was sent for E5: (1) the proteomics action `normalization-ruv-diagnostics` (`computeWorkflowDiaRuvDiagnosticsAction`) with its requests in the proteomics tab, and one test of it in the panel file (13 tests in the file): "T13 the proteomics action reads the head before a run and, after it, the run's factors, tested matrix and saved estimate" on the small checkpoint fixture with a classic run of `groups_all_features`, k = 1 by the user; (2) after the coordinator's note on the KIT-314 Part A implementation audit (IA-07: `omicBatchDeclaration` returns the class `estimable` for a design of one group), D1 returns the status `no_group_contrast` without the class for such a design, and one test of it in the statistics file (33 tests in the file).

| Side | Prediction |
|---|---|
| base | both new tests fail: the proteomics test at its first expectation (the operation is not registered), the D1 test errors (`ruvDiagD1` absent) |
| head | both pass |

Not predicted with confidence (never run): the proteomics test's D7 status on the small fixture is compared with `ruvDiagD7` called by hand on the stored uncorrected matrix and the design's W1, whatever the status is; the estimate saved beside a user's k is expected to let D3 read it (`ok`); the limpa half of the action (state `ruv_covariates`, product `ruv_covariates_science`) has no test in this file on this base and is unverified.

Dependents expected to move, beyond E5's list: proteomics tab tests that open the normalisation tab on a session owner with the RUV design panel on now compute the before stage in process (two more head publications, log lines when a state holds no protein table); the registered-operation list gains `normalization-ruv-diagnostics`.

## E6. Dependents (committed before the request)

**Plan, and its difference from ticket 6.1 (c).** The dependents are 110 files: every test file that names a function, text table, registry list, server or run function this ticket edits, the files ticket section 4 names, and the consumers of `helper-gui-entry.R`. From the seconds recorded per file by earlier runs (63 of them known, about 6.5 h of job time for one side; 47 unknown) both sides would cost about 80 core-h, above what the 79 core-h engineering ceiling leaves. So the request runs the **head only** (`base_commit` "none"), and a file that is not `ok` on the head is then compared with the base: for a file that run 47317595517 (KIT-314 Part A dependents, whose head is this ticket's base 91d97960, same runner image, same extra package) holds, with that run's record; for any other, with one base request of those files alone. A file that is `ok` on the head with no skip it did not have before needs no base side to show that nothing failed. `test-kit247-design-resave.R` runs with a 90-minute limit (coordinator, 2026-12-04).

**Known on the base (run 47317595517, head side at 91d97960), expected unchanged on the head:** `test-gui-entry-proteomics.R`, `test-gui-entry-lipidomics.R`, `test-gui-entry-metabolomics.R`, `test-gui-entry-transcriptomics.R` fail (stored recordings, moved by earlier tickets, VAL-410 re-record) and `test-omic-design-module.R` fails (KIT-314 Part A's own predicted digest differences); `test-kit247-design-resave.R` did not finish in 45 minutes there.

**Expected to move because of this ticket (each a stored reference or a list, not a behaviour):**
1. Lists of registered operations and of a binding's publications gain the four `*ruv_diagnostics` names: candidates `test-workflow-operation-registry.R`, `test-workflow-omics-declarations.R`, `test-workflow-trx-declarations.R`, `test-workflow-omics-binding-steps.R`.
2. Text digests of `omicGuiRuvTexts` and UI digests of the normalisation tab where the RUV design section is shown (one new region): candidates `test-omic-norm-module.R`, `test-omic-norm-ruv-design.R`, `test-kit304-prot-ruv-default.R`, `test-kit312-gui-control-list.R`, and within the four `test-gui-entry-*.R` files additional lines of the same kind.
3. Counts of requests or calls in a normalisation run or at tab entry on a session owner with the section shown (proteomics, transcriptomics): two more per stage; candidates `test-trx-norm-module.R`, `test-kit261-norm-run-button.R`, `test-prot-norm-worker-figures.R`, `test-prot-norm-core.R`, `test-kit266-limpa-combined-qc-figure.R`, `test-workflow-omics-worker.R`.
4. Counts of head publications, saves or reads on a session owner while the normalisation tab is shown (each accepted product is one head publication): candidates `test-workflow-omics-application-reads.R`, `test-omics-norm-state-guards.R`.

**Expected the same (`ok`):** every file that calls the estimate of the number of factors (E2), the record and replay files (`test-workflow-analysis-record.R`, `test-kit129-run-path.R`: no diagnostics run there, so no section), the KIT-312 and KIT-314 files other than the UI digest above, and all others.

A failure outside classes 1 to 4, or in a file predicted `ok`, is a finding and is analysed before any correction (one correction pass per failure group).

## E7. The T9 decision guard (committed before the request that runs it)

One test added to `tests/testthat/test-kit316-ruv-diagnostics-panel.R` after request `kit316-c-newfile-1` was sent ("T9 guard: the option table, the chosen design and the run's settings are the same with the diagnostics absent, present and extreme"); it is run on the head with the dependents request, which lists both KIT-316 test files.

| Side | Prediction | Mechanism |
|---|---|---|
| base (not run for this test alone) | errors | its first statement calls `buildRuvDiagnosticsProduct`, which the base does not define; the same mechanism request `kit316-b-newfile-1` observed for the seven tests of this file that call it |
| head | passes: 4 identity expectations (two omics, diagnostics present and extreme against absent) and 4 on the arguments of the functions that decide | `omicNormRunSettings` reads `norm_data$assay_names` only; none of the four deciding functions takes the tab's state |

Not predicted with confidence (never run): `omicNormRunSettings` is called with a plain list for `input` and for the plot settings; a field it reads that the list lacks would error as a defect of the test's fixture, not of the guard.

## E8. R CMD check, base against head (committed before the request)

Request with no test files, `check` on, base 91d97960 (KIT-314 Part A head, this branch's base) against the head.

Prediction: the same counts of ERRORs, WARNINGs and NOTEs on both sides, and the same texts except where a text lists the package's files or its size. Mechanism: the ticket exports nothing (no `NAMESPACE` or `man/` change; every new function is `@noRd`), the two new R files are in `Collate` in the order their callers need, every call into another package is `pkg::name` of a package already in `Imports` and already used by the base, the plots read columns through `.data` (imported on the base), and the head installs (the test jobs of three requests loaded it).

Not predicted with confidence: a NOTE of the kind "no visible binding" or "no visible global function" for a name of the new files would be this ticket's and is corrected; a NOTE on non-ASCII characters in the new R files likewise.

The dependents request (E6) also lists the two KIT-316 test files, so 112 files; it is ordered by the seconds earlier runs recorded, longest first, because the shards are dealt round-robin.

## E9. The base side of the dependents that are not `ok` on the head (committed before the request)

Run 47339543118 (head 75fd4b94, 112 files): 84 `ok`, 28 `failed`, no time-out, no crash; both KIT-316 files `ok`; `test-kit247-design-resave.R` `ok` under the 90-minute limit. Five of the 28 are in run 47317595517 at the base commit with the same counts (`test-gui-entry-{proteomics,lipidomics,metabolomics,transcriptomics}.R`, `test-omic-design-module.R`), as E6 expected; E6's "additional lines of the same kind" in the four GUI-entry files did not appear (same counts). The other 23 have no base record, so one request runs those 23 files on the base alone (`package_commit` 91d97960, no second side). Read from the head's failure messages before the base is seen:

| Group | Files | Prediction for the base |
|---|---|---|
| A. Not this ticket's: stored references earlier tickets moved (the transcriptomics corpus manifest and its product digests; recorded states, provenance and outputs of the DA, enrichment, summary and declaration journeys; legacy DA digests; a run list of KIT-254) | `test-kit129-run-path.R`, `test-trx-da-without-ruv.R`, `test-kit274-trx-no-ruv-export.R`, `test-kit224-ruv-feature-levels.R`, `test-module-ci-trx-norm.R`, `test-module-ci-trx-summary.R`, `test-module-ci-trx-qc.R`, `test-workflow-trx-declarations.R`, `test-workflow-omics-declarations.R`, `test-omic-da-module.R`, `test-omic-enrich-module.R`, `test-omic-summary-module.R`, `test-prot-ruv-factors-in-model.R`, `test-kit254-omics-correlation-skip.R`, `test-dia-limpa-ruv-rules.R`, `test-kit127-omics-ruv-factors.R` | `failed` with the same failing tests, the same counts and the same messages as the head |
| B. Failing on the base already, with differences added by this ticket inside the same expectations or beside them | `test-workflow-operation-registry.R` (the list lacks an earlier operation on the base too; the head adds the four diagnostics names: class 1), `test-workflow-omics-binding-steps.R` (the registry part gains two publications and the declarations file's hash moves: class 1), `test-omic-norm-module.R` (UI digests and registered outputs: class 2), `test-trx-norm-module.R` (the outputs list gains `ruv_diag_*`: class 2; the managed run's operations gain two `trx_ruv_diagnostics` and its notices two lines: class 3; base 16 failed expectations against the head's 18), `test-prot-norm-core.R` (recorded states and products differ on the base already; one count of calls, `skipped$calls`, may be this ticket's: class 3 or 4) | `failed` in the same tests; the counts equal or lower by the expectations named |
| C. This ticket's alone | `test-prot-norm-worker-figures.R` (the tab entry's and the run's action lists gain the two diagnostics requests: class 3), `test-omic-norm-ruv-design.R` (the registered outputs gain `ruv_diag_assay*`; the page holds two disclosures where the test counts one, and the new one is open, as ticket 3.6 requires: class 2) | `ok` |

A base result outside this table is analysed before anything is corrected. The assertions of group C and the class 1 to 3 parts of group B are hard-coded lists and counts in existing test files, not stored recordings; whether they are edited in this ticket or left to the VAL-410 re-record is stated in the outcome file after the base is read.

## E10. The transcriptomics route test (committed before the request)

Why it is added: the dependents run showed the transcriptomics after stage executing inside the existing module journeys (its D3 and D7 sentences are rendered with numbers in the captured outputs of `test-trx-norm-module.R`), but no test compared its numbers with a direct call, and D7's noise term there reads 1.00 for a run with two factors. That number is not explained by reading; the test below checks the wiring it rests on (which matrix is tested, which factors, matched to which samples).

One test added to `tests/testthat/test-kit316-ruv-diagnostics-panel.R` (15 in the file): "T13 the transcriptomics action reads the TMM log-CPM before a run and, after it, the run's log-CPM, its factors by sample name and its saved estimate". Fixture: the KIT-040 corpus generator's small corpus (three biological samples per group, two runs each), filtered, QC finalised, then the declared design `groups_all_features` with k = 2 given by the user, as `test-trx-ruv-designs.R` runs it. Base is `kit-316-base-file` (91d97960 plus the two test files as of this commit), so the request also gives the T9 decision guard its base side (E7).

| Side | Prediction | Mechanism |
|---|---|---|
| base | the new test errors at its first request; the T9 decision guard errors at its first statement; the other 13 tests as in run 47335801483 | "unknown transcriptomics publication"; `buildRuvDiagnosticsProduct` is not defined |
| head | 15 tests pass, 359 expectations (346 + 13), none skipped | |

Stated before the run, as the test asserts: the before stage equals `buildRuvDiagnosticsProduct` on the state's object (scale `tmm_log_cpm`); after the run D7 is `ok` with 2 terms and its pairs equal `ruvDiagD7` called on the saved log-CPM of the state's genes with the factors computed by direct calls of `RUVSeq::RUVs` on the upper-quartile counts, rows named by the counts' samples and matched to the log-CPM's columns by name (1e-12); the shuffle part reads the estimate saved beside the user's k (`estimateRuvFactorCount` replaced by a function that stops) and D8 has the status `not_supplied_controls`.

Not predicted with confidence (never run): that the estimate saved beside a user's k on this corpus is one D3 can read (a refused estimate would give another status than `ok`); the fixture's mechanics outside `trxDeclReference` (the corpus is generated and used without the stored KIT-040 products' hash checks). If D7's pairs differ from the direct call, the after stage's inputs are wrong and that is a defect of this ticket's code, corrected in the one pass.

**E10 addendum (after run 47375559193, before the re-run).** The head failed one expectation of the new test: it expected the scale name `tmm_log_cpm` after a run, and `buildRuvDiagnosticsProduct` names the after stage's scale `as_normalised` on every route (the lipidomics test asserts the same name). The expectation was this test's error, not the code's; it now reads `as_normalised`. Prediction for the re-run of the panel file on the head alone (the base side is run 47375559193's and does not depend on the changed line): 15 tests pass, 359 expectations, none skipped.

## E11. After the merge of origin/v0.9-staging (53ab6227, KIT-312 + KIT-315): the T9 work it released, the two test files made green, and the files the merge brought (committed before the request)

Merged head: 41fe8400 (merge of 3907cde3 and 53ab6227; one conflict, `NEWS.md`, both sides' entries kept). No `R/` line of this ticket changed in the merge or after it. What the merge changes for this ticket: with the option unset the RUV design section, and so the diagnostics section and its requests, are on for lipidomics and metabolomics too (`omicGuiRuvDesignEnabled`, VAL-574); their tab opens on the Skip entry (`none`, VAL-575); a held control list pre-selects `supplied_controls` (`omicNormRuvMarkTable(controls = TRUE)`).

**Test changes of this ticket's own file** (`test-kit316-ruv-diagnostics-panel.R`, still 15 tests):

- "T9 no diagnostics text gives a verdict ...": the verdict words are also read in every omic's own table (proteomics on both routes, transcriptomics, lipidomics, metabolomics; each must carry every `diag_` template). 5 tables x 12 = 60 expectations more.
- "T9 guard ...": run under the shipped gate (option unset). For lipidomics and metabolomics the run's settings (`omicNormRunSettings` with `omicNormRuvDesignChoice(input, table, omic)` on the run's own input, `omicNormRuvInput`) are compared with the diagnostics absent, present and extreme for four entries of the panel: the Skip entry (mode `skip`), a declared design (`groups_all_features`), the legacy radio (`automatic`) and supplied controls with a held list of three identifiers (`supplied_controls`, the three ids in the request). The pre-selection is asserted from the table and the two flags alone: `none` without a list, `supplied_controls` with one, with and without technical replicates, and the availability key carries it. 42 expectations where there were 8.

**Test-only edits of two existing files** (coordinator's decision 2 of 2026-12-05; outcome file, deviation 9). Each changed line, as numbered in the merged head's files before the edit:

| File | Line | Was | Is |
|---|---|---|---|
| `test-prot-norm-worker-figures.R` | 116 (KIT-122 E1) | `tab_entry = figures` | `tab_entry = c(figures, diagnostics)`, with `diagnostics <- rep("normalization-ruv-diagnostics", 2L)` and a comment line added above |
| `test-prot-norm-worker-figures.R` | 245 (KIT-122 composite) | `tab_entry = figures` | the same, with the same two added lines |
| `test-prot-norm-worker-figures.R` | 351 (KIT-182 T8) | `list(tab_entry = figures, ...)` | `list(tab_entry = c(figures, rep("normalization-ruv-diagnostics", 2L)), ...)`, one comment line added above |
| `test-omic-norm-ruv-design.R` | 417 (expected new outputs of the tab, one expectation per omic) | `slots)), info = omic)` | `slots, sub("ruv_k_estimate", "ruv_diag", slots))), info = omic)`, one comment line added above |
| `test-omic-norm-ruv-design.R` | 458 | `closed <- regexpr("</details>", html, fixed = TRUE)` | the first closing tag after the k rule's own opening: `closed <- opened + regexpr("</details>", substring(html, opened), fixed = TRUE) - 1L`, one comment line added above |
| `test-omic-norm-ruv-design.R` | 459 | `expect_length(gregexpr("<details", html, fixed = TRUE)[[1L]], 1L)` | counts `<details class="ruv-design-k-why"` |
| `test-omic-norm-ruv-design.R` | 460 | `expect_false(grepl("<details[^>]* open", html), info = omic)` | reads `<details class="ruv-design-k-why"[^>]* open` |

Nothing else in either file changes. What the edits assert is unchanged for the k rule's disclosure (one, closed, the rule panels inside it); what they no longer assert is that the page holds no other disclosure (the diagnostics' is open, ticket 3.6).

**Base** is `kit-316-base-file` rebuilt for this head: its earlier head (91d97960 plus this ticket's two test files) merged with origin/v0.9-staging, then the four test files above as of this commit. It holds none of this ticket's `R/` code.

| File | Base | Head | Mechanism |
|---|---|---|---|
| `test-kit316-ruv-diagnostics.R` | 32 tests error and the T4 guard passes (5 expectations), as in run 47335801483 | 33 tests, 346 expectations, 0 failed, 0 skipped (as run 47339543118) | unchanged file; the functions are absent on base |
| `test-kit316-ruv-diagnostics-panel.R` | 71 passed, 1 failed, 15 errors: as run 47375559193 (11, 1, 15) with the 60 new expectations of the T9 texts test passing on an empty set of templates before that test errors; the T9 guard errors where it builds the planted products; no test passes as a whole | 15 tests, 453 expectations (359 + 60 + 34), 0 failed, 0 skipped | `buildRuvDiagnosticsProduct` and the `diag_` templates are absent on base |
| `test-prot-norm-worker-figures.R` | 68 pass, 3 fail (the three edited lists: base requests no diagnostics) | 71 pass, 0 fail | the two requests of the tab's entry |
| `test-omic-norm-ruv-design.R` | 1149 pass, 4 fail (line 417's list, once per omic: base has no `ruv_diag_assay<n>`); the three disclosure lines pass on base | 1153 pass, 0 fail | staging's count on its own tree is 1153 (run 47425093613) |
| `test-kit315-lipid-metab-ruv-panel.R` | 224, ok | 224, ok, the same | its journeys run through the reference runners, which request no diagnostics; its HTML checks name single inputs |
| `test-kit312-audit-repairs.R`, `test-kit312-correction-pass.R`, `test-kit312-trx-controls-removed.R` | ok (26, 44, 31) | the same | no tab is entered |
| `test-kit294-lipid-metab-ruv-default.R`, `test-kit304-prot-ruv-default.R` | ok | ok, the same counts | they read single inputs of the rendered tab, or compare two renderings made under the same option |
| `test-omic-norm-module.R` | failed (it fails on staging: 550 pass, 89 fail in run 47425093613; its stored digests wait for the VAL-410 re-record) | failed; the failures differ from base's only by classes 2 and 3 of E6, now also for lipidomics and metabolomics: the UI digest moves, the registered outputs gain `ruv_diag_assay<n>`, and the tab's entry and a finished run request the diagnostics | on this head the section is on for lipid and metab, so the drive of their tab enters this ticket's observer |

Not predicted with confidence: the number of failing expectations of `test-omic-norm-module.R` on the head (the drive's in-process route computes the diagnostics inside the module for the first time for lipidomics and metabolomics; a failure there is logged by the tab and stops no step, so no new error is expected; a changed state, table or figure digest would be a defect of this ticket); whether `test-kit294` or `test-kit304` hold an expectation over the whole rendered tab that this section moves (none found by reading).

A head failure in a file predicted `ok`, or a difference outside classes 2 and 3 in `test-omic-norm-module.R`, is investigated before anything else is sent (one correction pass).

### E11 addendum (committed before the re-send): the one file of run 47431910208 that was not as predicted
`test-kit312-trx-controls-removed.R` gave 23 passed and 2 failed on both sides. Both failures are the corpus manifest digest inside `trxDeclReference` (`helper-workflow-trx-declarations.R:34`), which differs off the laptop unless the request sets `MULTISCHOLAR_TRX_MANIFEST_NOTE=1` (the switch every request that runs a `trxDeclReference` file sets; request `kit316-h-merged-1` did not). An instrument defect of the request, the same on base and head, no result (VAL-54). Re-send 1 of at most 3: that file alone on the head with the switch set, no base side. Prediction: `ok`, 31 expectations, none failed.

## E12. D6, the estimated factors, after KIT-313 landed (merge d69c18d27; committed before the request `kit316-i-d6-1`)

Bounded item (coordinator, 2026-12-05): D6 in the package, with its unit tests; no simulator send. Head = the commit that holds this text; base + files = the tree of f3f75deef (the merged head before D6) with the two KIT-316 test files of the head.

What the head adds: `ruvDiagD6` (per factor the multiple correlation with the groups, with the batch when one is declared, the joint value by `ruvFactorDesignCorrelation`, the references by `ruvDesignCorrelationReference` at k = 1 and at the run's k), returned with D7 by the cheap part of the after stage; the per-factor values are the ones the step saved for UVR-070 where its product keeps them (classic proteomics, DIA with limpa, lipidomics, metabolomics) and UVR-070's own function on the same factors where it keeps only the largest (transcriptomics); the sentences, the plot, the heading and the record section; a legacy option now gives one sentence for D6, D7 and D8 together (under D7's heading), where D7 and D8 each gave it before.

**Predictions.**
- `test-kit316-ruv-diagnostics.R`: head, all 37 tests pass. Base + files: the four tests named "T7 D6: ..." fail (`ruvDiagD6` does not exist), the other 33 pass.
- `test-kit316-ruv-diagnostics-panel.R`: head, all 17 tests pass. Base + files: ten fail, each on an expectation that names D6 or the single legacy sentence: "the product after a run holds D2, D5, D6 and D7 ...", "T11 the record section keeps every value ...", "T9 no diagnostics text gives a verdict ...", "T14 every sentence is a template ...", "T14 D6: one sentence per factor ...", "T15 with declared technical replicates ...", "T13 the registered action gives the numbers ...", "T13 after a first-pass run D6 and D7 read the run's own factors ...", "T13 the proteomics action ...", "T13 the transcriptomics action ...". The other seven pass on both sides: the cheap product before a run, the section of T14, T16, the T8 T10 guard, the record and its replay of T11, the managed session of T13 and the T9 guard.
- In the first-pass route test the lipidomics step runs KIT-313's check at k = 2 on complete data and does not refuse (the limits table holds no row); D6's joint value equals the step's recorded `ruv_design_correlation` within 1e-12 and its per-factor values are the recorded ones, bit for bit.
- Not run here and not claimed: the dependents, R CMD check and every other test file on the merged head (the merged-head engineering pass after KIT-314); no simulator request.

One correction pass if a prediction fails (AGENTS.md); a mechanics failure with no result is re-sent under VAL-54.

## Frozen ahead of section 5 (coordinator, 2026-12-05)

**P-R13, the denominator.** Per contrast, the share above an overlap of 5 and the reading "lead by the share" are computed among the features with a missing value among the samples of that contrast's two groups (`pair_missing` and its count above 5 in D7's record), as ledger row VAL-563 reads. The reading's count (features above an overlap of 5) stays as ticket 5.5 writes it, over features with a missing value in any sample. This is fixed before any public request and is not changed by a result.

**D2's share** is the share on the features measured in every sample, read against the level drawn on the same features (the share over all readable features is printed without a level and judged by no criterion). A1 for D2's set level uses that pair.

**Engineering ceiling** 124 core-h (79 raised by 45 for the dependents pass on the merged head).

**Owed on the merged head, each changed line named before the request that runs it:** the test-only edits of `test-prot-norm-worker-figures.R` and `test-omic-norm-ruv-design.R` (outcome file, deviation 9). Named in E11.

## L1. Simulator lifecycle, timing and a timing-only pilot on a head without KIT-313 and KIT-314 Part B (coordinator's direction, 2026-12-05; committed before the first simulator request)

**What this is, and what it is not.** The coordinator directed the simulator lifecycle and the pilot now, on the current head (kit-316 with origin/v0.9-staging 53ab6227 merged: KIT-312 and KIT-315 are in; KIT-313 and KIT-314 Part B are not). Ticket 5.1 names the merged head of all four as the run head, and 5.5 with K-07 freezes the section-5 predictions before any request and never from pilot results. That freeze is not possible yet (it needs KIT-313's and KIT-314's committed cell and seed tables and their package functions). So these requests are **not counted evidence**, they are **not the lifecycle of record** for the arms that need the missing merges, and they are **blind**: every run copy is called with `K316_REDACT=1`, under which no diagnostic value, no measure of the test, no k and no KIT-313 or KIT-314 statistic is written (run rows; `s2-data.tsv`; `E` in `s3-timing.tsv`; the digits of a refusal's message in `s3-events.tsv`). What leaves the runner: the row statuses, the seconds and megabytes, the generator record, the data fingerprint, the number of values an arm produced, in the lifecycle the status of each diagnostic and the largest difference between the product and the direct calls. The logs that can carry k in a refusal's text (`s1-runs.log`, `s2-errors.tsv`, `s4-notes.tsv`) are read on the runner by the lifecycle script and are not uploaded (`out_pattern`). The statuses of five lifecycle runs on pilot seeds are instrument observations; no magnitude of section 5 is derived from them or from the pilot.

**What the missing merges take out of these runs (for the pilot record).**
- **KIT-313 absent:** D6 (`ruvFactorDesignCorrelation`, `ruvDesignCorrelationReference` are not on this head; the diagnostic is not built yet); arm 64 and its reference arm 31 (`ruvFirstPassRankControls`, `ruvFirstPassKeepCount`), so D7 under `first_pass_nulls` and H65's A2 mark; the joint-check columns of the base scripts. H65 runs here with arms 1, 2, 7, 8, 61, 62, 63, for its time only. Head B does not exist yet.
- **KIT-314 Part B absent:** arm 65 and its reference arms 51, 52 and 17 (the package's batch routes), so D1's cost clause (A3: D1 against arm 51) and D7 for `batch_in_model` and `groups_all_features_batch`. Part A is in the head, so D1's layout, D2, D3 with the batch removed and D4 on the declared cells (S8, BP25, BP50, BU, BC, BM, BN, BA) do run.
- **KIT-314 has no lipid/metab run copy** (its header: "S4 follows the lipid/metab wiring"): BP25, BP50, BU, BC and BM do not exist in that script. Here S8's known batch is declared through `k314Setup`; the other five are "not checked" for lipidomics and metabolomics unless KIT-314 delivers them before the freeze.
- **Not built yet in the run copies:** the three reference-arm medians of 5.1 (unmoderated and moderated standard-error ratio, interval half-width ratio); they read the fits of arms that are run anyway and add no estimate.
- **Unaffected:** D1 (layout), D2, D3, D3 with the batch removed, D4, D5, D7 for the factors of arms 7, 8 and 9, D8: this ticket's own code on this ticket's own inputs.
- **Repeated on the merged head before any counted request:** the lifecycle for arms 64 and 65 and the reference arms 31, 51, 52, 17, D6 and the batch options; the fingerprint and seed checks; the pilot seconds of those arms. Until then their cost in the projection is an extrapolation and is labelled so.

**Scripts** (`sim/`, evidence tooling; nothing under `R/` changes): `k316_common.R` (pins of the KIT-313 scripts at 4c4a3c10 and of KIT-314's run copies at 85f528d1, by sha256), the run copies `k316_s1.R` (classic), `k316_s2.R` (limpa), `k316_s3.R` (transcriptomics), `k316_s4.R` (lipid/metab), `k316_lifecycle.R`, `k316_timing.R`, `k316_parse.R`. New arms 61 to 65, new cells T025 43, T05 44, T1 45, CR 46, R6N12 47, rule cells BN 37 and BA 38 (C0's generator, arms 1 and 61), as the header of `k316_common.R` lists them.

**Script facts found while writing the run copies (each bears on the section-5 freeze; none is decided here).**
1. **Limpa draws every factor without an orthogonalisation** (the tie to the groups is rho in expectation, random per run). CR there is the centre's generator under index 46, and no limpa cell has the tie fixed at exactly 0: the "not A1, predictions only" list and P8 have no limpa cell.
2. **Lipid/metab: "strength" is the whole unwanted part** (drift and factor, split equally; 3 at the centre). T025, T05 and T1 set that total to 0.25, 0.5 and 1, so the drift is scaled with the factor. The alternative, the factor alone at those strengths with the drift left at 1.5, would leave D3's largest share dominated by the drift at every step. Recommendation: the total, as written; to be confirmed at the freeze.
3. **Lipid/metab: the decoy layout follows the injection order** (the first half of each group is injected early), so it is tied to the drift: the decoy-layout D2 on C0 and CR is not a null there (C3 has no drift). The realised correlation is recorded per run (`drift_decoy_cor`). This goes into derivation (i).
4. **S8 has no arm 63 in classic, limpa and transcriptomics** (KIT-314's declaration cells run no arm 8); in lipid/metab it has.
5. **Transcriptomics draws its control lists inside arms 8 and 9**; arms 61 to 64 redraw them from those arms' streams (as arm 22 does) and then set their own stream, so no stream moves.
6. **D8's kernel per script:** classic repeats arm 8's `computeRuvCovariates` on the complete proteins without the held-out rows; limpa uses the route's own `computeDiaRuvCovariatesByRule` (supplied list, the run's k), which also applies the route's k limit; transcriptomics repeats arm 8's RUVg with the upper-quartile normalisation recomputed on the kept genes (the package's route keeps the full-matrix log-CPM rows); lipid/metab repeats arm 8's `ruvW`, never called (5 controls per assay).
7. **The forced "not computable" run** passes the first 15 features to arm 61 in every script (ticket 5.2 names this for transcriptomics and "a cell with fewer than 20 complete features" elsewhere: the same condition without another cell).
8. **BN and BA run through the scripts themselves** (arms 1 and 61), not through KIT-314's assertion; no `k314-declarations` file is written, the declaration class is on the rows.

**Order of requests (branch run-tests; each a new file; `fetch_refs` kit-313 and kit-314; `blas` reference; 4 cores).**
1. `kit316-s-parse-1`: `k316_parse.R`. Prediction: every R file of `sim/` parses and the four dry runs exit 0 ("N edits applied ... patched text parses"). An anchor not found, a pin that does not match or a parse error is an instrument defect, corrected and re-sent (VAL-54).
2. After 1 is green, together: `kit316-s-lc-s1-1` to `-s4-1` (`k316_lifecycle.R <s> <out> 4`) and `kit316-s-timing-1` (`k316_timing.R`).
   Lifecycle prediction, every script: every row of `lifecycle-<s>-checks.tsv` passes. In detail: the run copy exits 0 and finishes; the k316 columns are present; no row crashed; arms 61, 62, 63 present for runs 9101 to 9105 in C0, CR, T025 and R6N12, arms 61 and 62 in S8 (and 63 in lipid/metab), arm 61 alone in BN and BA; each `ok` row holds a status for D1, D2, D5, D3, D4 (arm 61), D2, D5, D7 (arm 62) and D2, D5, D7, D8 (arm 63) in every assay; seeds equal the rule (S8 index 15, 18 in limpa); arm 61's D2 and D5 and arm 62's D7 equal the direct calls with difference 0 (limit 1e-12); T025 strength 0.25, C0 3; CR's factor not orthogonal in all five runs; R6N12 n 12 and rho 0.6, realised exactly in classic, transcriptomics and lipid/metab; BN and BA `aliased` for KIT-314's options; the redaction holds; C0's and S8's fingerprints equal the unpatched KIT-313 script's; forced run 9102: arm 61 `ok` with D3 and D4 `not_computable`; forced run 9103: arm 62 `crashed`, nothing else, message in the log; timeout: every arm 61 row `ok` with D3, D3 with the batch removed and D4 `timed_out`; unknown cell: non-zero exit.
   Expected statuses that are not failures: `refused` rows of arms 62 and 63 where the script's own rule refuses k = E (counted); D8 `outside_validated_size` in lipid/metab (5 controls) and `no_factor` where E = 0; D7 `no_terms` where E = 0; D5 `no_control_in_data` for arm 62 in lipid/metab (arm 7's matrix holds the features alone).
   Stated uncertainty, not a prediction: the unpatched lipid/metab script starts with its own identity check of the shared kernels (`checkSharedKernels`), written before KIT-312 and KIT-315 changed the ITSD step. If it stops on this head, the lipid/metab lifecycle fails at "exits 0": that is a finding about the KIT-313 script on a head with KIT-312, reported to the coordinator, not patched here.
   Timing: a measurement, no number predicted. 20,000 by 100 is exactly at the automatic size limit (complete x n^2 = 2e8, not above), so the automatic request is attempted there and may end `timed_out` at 300 s; either outcome is recorded. A step above 1,500 s is stopped and recorded.
3. After the lifecycle rows are read: the **timing-only pilot**, `K316_REDACT=1` and no `K316_LIFECYCLE` (statuses blank too), 20 runs per cell (seeds 9101 to 9120), arms 1, 2, 7, 8, 61, 62, 63: classic and transcriptomics the 27 run cells of 5.3 (C3, CR, S13, C0, S14, T025, T05, T1, C1, S1, S4, S7, C5, S3, S11, R6N12, C4, C7, G4, G6, H65, S8, BP25, BP50, BU, BC, BM), lipid/metab the 22 it defines, limpa its 9 (C0, C3, CR, C5, T05, R6N12, S8, BU, H65). Several requests per script in parallel, sized from the lifecycle's seconds so that each stays under half of the 300-minute job limit. Prediction: exit 0, finished, no crashed row; `refused` only by the designed refusals. Read: seconds per arm and cell, peak megabytes of the new arms. BN and BA carry no pilot (5.3).
4. The projection per script (new arms separately; arms 64 and 65, D6 and the reference arms 31, 51, 52, 17 extrapolated and labelled) against the simulator ceiling of 355 core-h and the total of 495 is committed and reported. **No counted request follows without the coordinator's word.**

**Budget.** Parse about 0.6 core-h; lifecycle about 1 to 2 per script; timing about 3; pilot prior 13.8 core-h for the base arms (ticket 6.2) plus the new arms, unknown until the lifecycle. All inside the 4.0 (lifecycle with timings) and 13.8 plus new-arm lines of 6.2; an overrun of the lifecycle line is reported with the spend. VAL-54: at most three re-sends per run, each recorded.

### L1 addendum A (committed before the re-send `kit316-s-lc-s1-2`): the classic lifecycle, corrected

Run 47441909199 (classic) was not as predicted: every arm 61 row crashed (35 rows) and 14 of 69 checks failed, all of them consequences. The other three lifecycles passed every check (limpa 69, transcriptomics 69, lipid/metab 70). Cause, found by reading the patched text (the log is not uploaded): the lifecycle-only comparison in arm 61 calls `sweep(values, 2L, ...)`, and the classic script defines `sweep` as a local function of its run, so R reached that one. Instrument defect in the run copy; no package code and no diagnostic is involved; the branch runs only under `K316_LIFECYCLE`. Correction: `base::sweep` in `k316_s1.R` (one line). The same line in `k316_s2.R` is left as it is: limpa's `sweep` is a value, not a function, and its lifecycle passed.

Added to `k316_lifecycle.R` for the next such failure: `lifecycle-<s>-crashes.tsv`, the log lines of arms 61 to 65 (and of a whole-run failure) that are not refusals, with every digit of a text longer than 12 characters masked. The blind statement of L1 stands: no k and no value leaves the runner.

The re-send is one request of two scripts in this order: `k316_parse.R` (the parse check of the changed files), then `k316_lifecycle.R s1`. Re-send 1 of 3 (VAL-54). **Prediction:** the parse script exits 0; every one of the 69 checks of `lifecycle-s1-checks.tsv` passes, as L1 item 2 says; the crash table holds the forced failure of arm 62 in run 9103 and nothing else.

Order of the pilots, a deviation from "after the lifecycle rows are read" only in that it is per script: the transcriptomics, lipid/metab and limpa pilots were sent when their own lifecycle rows had been read and passed (their run copies are unchanged since the parse check 47438624508); the classic pilot waits for this re-send.

Pilot shards (my choice; the coordinator asked for maximal sharding): one request per about ten minutes of expected run time, which is about the set-up time of a job; more shards than that add set-up cost and no wall time. Transcriptomics 9 requests of 3 cells, lipid/metab 4, limpa 5, classic 4.

### L1 addendum B (coordinator's decisions on the pilot stop point, 2026-12-05; recorded before any counted request)

1. **Three script facts, confirmed as read; they enter the section-5 freeze as written here.** (a) Lipid/metab: the "strength" of a cell is the variance of the whole unwanted part over the median residual variance (3 at the centre, split equally over the components present), so T025, T05 and T1 are totals of 0.25, 0.5 and 1. (b) Limpa draws every factor without the orthogonalisation, so CR in limpa is the centre's generator under its own seed index (46), and the realised tie is recorded per run. (c) Lipid/metab defines no BP25, BP50, BU, BC or BM: the marks that rest on those cells are "not checked" for lipidomics and metabolomics, and S8 is its only declared-batch cell beside the rule cells BN and BA. *Superseded on 2026-12-05 by KIT-314's lipid/metab run copy `k314_s4.R` (origin/kit-314 001e3a5e): see L2, "facts that changed". How the marks on those cells are read for lipidomics and metabolomics is a question for the section-5 freeze; nothing is decided here.*
2. **BP50 (and any relabelled layout) left with one batch level.** Found in the pilot at seed 439113 (run 9113; classic and transcriptomics). Counting rule for the freeze: the run is counted, its outcome is the class "not applicable", the number of such runs is reported per script and cell, and no seed is redrawn or replaced. KIT-314 corrects its guard so that such a run ends in that class and not in an error; until that correction is merged the rows of arm 7 and arm 62 of such a run are `crashed` with "missing value where TRUE/FALSE needed", which is this case and no other failure. Expected number at 300 runs when the true batch is six and six: 300 x 2 / 924 = 0.65 per script that runs BP50.
3. **Budget.** Simulator ceiling 405 core-h, ticket total 580; no cut step of 6.2; four-hour jobs; the saved-estimate reuse in arm 61's decoy request is not used. Projection of the counted runs with four-hour jobs: 301.1 core-h (`pilot/projection.tsv`).
4. **The blind statement of L1** stands for the merged-head requests with one correction made now: under `K316_REDACT` the lipid/metab run copy does not print the table of the script's sharing check, and the lifecycle does not upload the console of the unpatched script. The one k seen on the pilot's and the first lifecycle's consoles (C0, run 1, lipid/metab) is recorded in `outcome.md`.
5. **Public sets.** VAL-587 is the ledger row for the transport fallback in this ticket's public lifecycle and public stage.
6. **Order.** Nothing is sent until KIT-313 and KIT-314 Part B are on v0.9-staging and merged here; then the parse check and the four lifecycles on the merged head (the lifecycle of record, with arms 64 and 65, D6 and the batch options), the section-5 freeze, the implementation audit, and then the counted requests.

### L1 addendum C (committed before the request `kit316-s-parse-2`): the parse check after the merge of origin/v0.9-staging b51b7ba1 (KIT-313)

Merge d69c18d27. One conflict, `DESCRIPTION` (Collate: both sides added a file after `func_general_ruv_factor_count.R`); both are kept, `func_ruv_first_pass.R` before `func_ruv_diagnostics.R`. Eight R files and `NEWS.md` changed on both sides and merged without conflict; no top-level name is defined twice in `R/`; every signature KIT-313 changed gained arguments with defaults. The five KIT-313 simulator files at the pin 4c4a3c10 are byte-identical on the merged head. KIT-314's pins stay at 85f528d1 until KIT-314 lands (outcome item 14).

Request: `k316_parse.R` alone at the head that holds this text (the scripts job installs the package and loads it before the script). **Prediction:** the package installs and loads (the Collate order holds); the 8 R files of `sim/` parse; the dry runs exit 0 with 27 (classic), 22 (limpa), 23 (transcriptomics) and 18 (lipid/metab: one more than before, the sharing-check print of addendum B 4) edits applied and the patched texts parse. No test file and no lifecycle runs: nothing else is claimed for the merged head.

## L2. Re-pin to origin/kit-314 001e3a5e (not landed) and the engineering passes on that merged head (coordinator, 2026-12-05, "go wide"; committed before the requests)

**What this is.** The coordinator changed the hold: the KIT-314 run copies may be re-pinned to origin/kit-314's pushed head and the engineering lifecycle and unit-test passes run now, before KIT-314 lands; whatever KIT-314 changes before it lands is merged again and only what it touches is repeated, recorded as a repeat. Still held: every counted simulator request, the section-5 freeze, the public stage, anything decision-bearing. These runs are **not counted evidence**, **not the lifecycle of record** (that is the landed head's) and **blind** (`K316_REDACT=1`, as L1).

**Head.** kit-316 with origin/kit-314 001e3a5ec5a42296ffeda7fa4dcec5e1ded7814e merged (merge 9706ff732, no conflict; KIT-314 Part B and C on staging b51b7ba1). origin/v0.9-staging has moved on by ledger rows only (VAL-600 to 605) and is not merged (not asked).

**Pins** (`sim/k316_common.R`, by sha256; KIT-313's five files unchanged at 4c4a3c10): `k314_common.R` 38c9c118...09bfb, `k314_s1.R` 46946d6b...f0d0, `k314_s2.R` 6066b0b2...d9145, `k314_s3.R` 03bb91e1...2f15, `k314_s4.R` 658c92dd...1ae9, all at 001e3a5e.

**What changed in this ticket's run copies for the re-pin (evidence tooling only; nothing under `R/`).**
- Arm 62 no longer calls `k314GuardK` in classic, limpa and transcriptomics: it follows arm 7, which has no batch in its model and so no extended limit (KIT-314 audit F1, VAL-590). The pilot's crashed rows of L1 addendum B 2 (a relabelled layout with one batch level) came from that call; with it gone arm 62 has no such row.
- `k316Run` sets `K124_FIRST_RUN` from argument 6, as `k314Run` now does (KIT-314 audit F2), and leaves in the global environment what a KIT-314 run copy defines beside its edits (`k314S4Cells`).
- `k316_s4.R` is rebuilt on `k314_s4.R` (16 edits of its own after the wrapper's 19, where it listed 18 on the bare script). It no longer declares the batch itself: it reads the wrapper's `k314Setup`. Arm 62 reads the factors of arm 7 as the wrapper's arm 7 now estimates them, the package's `runOmicsRuvFactors("groups_all_features", k = E, "user")` per assay; an assay the package refuses makes the row `refused`.
- `k316_lifecycle.R`: S8 is a declaration cell in lipid/metab too.

**Facts that changed with KIT-314's copies (each bears on the section-5 freeze; none is decided here).**
1. Lipid/metab now defines KIT-314's cells B0, BP25, BP50, BU, BC, BM, C3-k314 and C4-k314 (L1 addendum B 1(c) said it defines none).
2. S8 is a declaration cell in lipid/metab as well: arms 1, 2, 7, 17, 51, 52 there, no arm 8, so no arm 63 (fact 4 of L1 now holds for all four scripts).
3. In lipid/metab arms 1, 7 and 17 are package-route arms on every cell (KIT-314 audit N-01), and the table a refused seed is scored with is arm 1's. The first pass of arm 31, and so arm 64's control ranking, reads that table (`runLipidsDA` without factors) where KIT-313's own runs read the harness's table.
4. C0-k314 and S8-k314 are no run cells any more (KIT-314 audit F12); a declaration with one batch level is the class `not_applicable_one_batch_level` and a classed refusal of arm 52, never an error.
5. The pilot's lipid/metab seconds (L1 item 3) were measured with harness arms 1 and 7; they no longer describe that script. The lifecycle's seconds table gives the first figures on the package routes; the projection is redone before any counted request.

**Requests (branch run-tests; `fetch_refs` kit-313 and kit-314; 4 cores; sent together).** `kit316-s-lc-s1-3` to `-s4-3`: each runs `k316_parse.R` and then `k316_lifecycle.R <s>`. No separate parse request: the parse check is the first script of each.

**Predictions.**
- Parse: the 8 R files of `sim/` parse; the dry runs apply 27 (classic: 16 + 11), 22 (limpa: 14 + 8), 23 (transcriptomics: 13 + 10) and 35 (lipid/metab: 19 + 16) edits and the patched texts parse. Checked locally by the splice emulation and bracket balance only.
- Lifecycle, every script: 85 checks, all passing. The complete set is C0, CR, T025, R6N12, S8, H65, BN, BA with arms 1, 2, 7, 8, 31, 61, 62, 63, 64: arms 61, 62 and 63 on C0, CR, T025 and R6N12; 61 and 62 on S8; 61, 62, 63 and 64 on H65, with the reference arm 31 there and on no other cell; 61 alone on BN and BA, both `aliased`. An `ok` row holds a status for D6 beside D2, D5 and D7 (arms 62, 63, 64). Arm 62's D6 and D7 and arm 61's D2 and D5 equal the direct calls (difference at most 1e-12). Seeds follow the rule (H65 index 22; 25 in limpa). C0's and S8's fingerprints equal the unpatched KIT-313 script's (the wrapper's generator edits in lipid/metab move no existing cell's data). Forced, timeout and unknown-cell parts as L1.
- Expected statuses that are not failures: as L1; and D6 `no_terms` where E = 0.

**Stated uncertainty, not a prediction.** None of the following has run before: D6 in a run copy, arm 64, arm 31 through `k316Arms`, H65 in the lifecycle, the lipid/metab copy on `k314_s4.R` (its arm 1 on BN and BA runs `runLipidsDA` on a design whose batch column is aliased with the groups, which KIT-314's own lifecycle does not do: it asserts those cells without running them). A crash there is an instrument defect of the run copy: read from `lifecycle-<s>-crashes.tsv`, corrected once, re-sent (VAL-54, at most three). A failed direct-call comparison, a moved fingerprint or a wrong seed is a finding and is reported before any correction.

**Budget.** About 1.5 to 2.5 core-h per script (the complete set is larger than L1's and lipid/metab runs package routes). Recorded on the simulator line, where L1's lifecycles are (ticket 6.2's lifecycle line), not on the engineering line.

## E13. The unit-test pass on the same merged head (dependents, the files the merges brought, R CMD check; committed before the requests)

**Head** as L2. **Base** for every comparison: origin/kit-314 001e3a5e, which this head contains. No base side is requested now. Reused evidence: KIT-314's own merged-head pass (`kit314-ax-merged-001e3a5e`, run 47486036614, head side and R CMD check at 001e3a5e, same runner image, same extra package, the transcriptomics switch set) is the base record for the files it lists; a file not `ok` on this head that it does not list gets one base request of those files alone, as E9.

**Files (126).** The 112 of E6 and E8, and 14 the merges brought or that read the routes this ticket reads: `test-kit312-audit-repairs.R`, `test-kit312-correction-pass.R`, `test-kit312-trx-controls-removed.R`, `test-kit313-first-pass-cap-and-check.R`, `test-kit313-replay-091-records.R`, `test-kit314-batch-audit.R`, `test-kit314-batch-classic.R`, `test-kit314-batch-limpa.R`, `test-kit314-batch-omics.R`, `test-kit314-batch-options.R`, `test-kit314-batch-trx.R`, `test-kit315-lipid-metab-ruv-panel.R`, `test-trx-ruv-designs.R`, `test-workflow-prot-declarations.R`. Checked by search: no other test file names a function, constant or output this ticket adds.

**Requests, sent together with the lifecycles.** `kit316-j-merged-1`: 125 files in 8 shards, ordered so that the round-robin deal is balanced (about 61 to 73 minutes of tests per shard from run 47339543118's seconds), and R CMD check on the head. `kit316-j-resave-1`: `test-kit247-design-resave.R` alone, 90-minute limit. Both set `MULTISCHOLAR_TRX_MANIFEST_NOTE=1` (outcome item 15) and `sva`. **Why 8 shards and not 20:** that one file takes about 70 minutes by itself, so no layout ends sooner than about 80 minutes; eight shards of the rest end at about the same time, and each further job adds its 10 minutes of set-up (0.7 core-h) and no wall time.

**Predictions.**
- `test-kit316-ruv-diagnostics.R` 37 tests, 393 expectations; `test-kit316-ruv-diagnostics-panel.R` 17 tests, 538 expectations; both `ok`, as run 47489091489. Mechanism: KIT-314 adds two options and a batch column to the routes; no fixture of these files declares a batch through KIT-314's options, the texts tables keep every `diag_` template, and the T9 guard names its four panel entries itself.
- The six `test-kit314-batch-*.R` files of Part B and C, `test-kit314-batch-declaration.R`, the two KIT-313 files, the KIT-312 files and `test-kit315-lipid-metab-ruv-panel.R`: the status and counts they have at 001e3a5e (expected `ok`). Read before the request: none of KIT-314's or KIT-313's test files asserts a list of requests, registered outputs, disclosures, notices or a digest of the tab.
- Every other file: the status it has at 001e3a5e. Where a file fails on both, the head's failures differ from the base's only inside classes 1 to 4 of E6 (lists of registered operations and publications; text and UI digests of the tab with the section; counts of requests at tab entry and after a run; counts of head publications). The files of E9's group C were edited in E11 and are expected `ok` (`test-prot-norm-worker-figures.R`, `test-omic-norm-ruv-design.R`).
- With the transcriptomics switch set (run 47339543118 did not set it), the files of E9's group A that failed on the corpus manifest alone are expected `ok` or to fail as at 001e3a5e; which of them is not predicted.
- R CMD check: the same ERROR, WARNING and NOTE counts as KIT-314's check of 001e3a5e in run 47486036614. This ticket exports nothing; D6 added one function and no dependency.

**Not predicted with confidence.** Whether a KIT-314 test drives the normalisation tab through a route that now enters this ticket's observer (a logged failure there stops no step; a changed state, table or figure digest would be a defect of this ticket). Whether a run under `batch_in_model` or `groups_all_features_batch` inside an existing journey reaches the diagnostics' run inputs with a record they do not expect: D7 and D6 for those two options are not built yet (they waited for KIT-314), so such a run is expected to give D7 `no_terms` or the factors as recorded, never an error; an error there is this ticket's defect and is corrected first.

**Reading rule.** A head failure in a file predicted `ok`, or a difference outside classes 1 to 4, is analysed before anything else is sent; one correction pass per failure group. A mechanics failure with no result is re-sent under VAL-54.

**Budget.** About 46 core-h on the engineering line (tests about 583 job-minutes from the recorded seconds, nine test jobs' set-up, one check job), which brings it to about 119 of 124. That leaves about 5 core-h: enough for a base request of a few light files, not for the 18 files that were not `ok` in run 47339543118 and are outside KIT-314's list (about 9 core-h), and not for a second full pass. Reported to the coordinator with the results.

## E14. On-disk audit F-01: on a managed proteomics session the diagnostics are never computed in the application (coordinator, 2026-12-05; committed before the request `kit316-k-f01-1`)

**Bounded item.** `tickets/kit/audits/AUDIT-ONDISK-20261205.md`, finding F-01. Before the repair `registerProtNormRuvDiagnosticsRequests` gave no runner while another module's action held the application, and the request then ran through the in-process route: `computeWorkflowDiaRuvDiagnosticsAction` in the application, with the whole state read there and the analyst's "Compute" unbounded.

**Repair** (`R/mod_omic_norm_ruv_diagnostics.R`, that function alone). On a managed session the route's runner is always the worker's; the in-process route is reached on an unmanaged session only. While another module's action holds the application the state observer requests nothing, leaves the head unrequested and looks again after 500 ms (`shiny::invalidateLater`, the managed step's own idiom), so the request is made once the application is free; the analyst's "Compute" waits the same way. The shared frame's route (lipidomics, metabolomics, transcriptomics) is unchanged: there one runner queues every tab's actions.

**Test added** (`test-kit316-ruv-diagnostics-panel.R`, "F-01 while another module's action holds a managed proteomics session ..."): a `testServer` probe on the proteomics route with a managed runner that records what it is given, an application whose `active` is set, and the KIT-082 probe on `computeWorkflowDiaRuvDiagnosticsAction`, `readWorkflowExecutionComponents` and `materializeWorkflowTable`.

**Request.** Head = the commit that holds this text and the repair. Base + file = the tree of c5e9531fb (the commit the audit read) with this head's test file; the two differ in nothing else that the file reads.

**Predictions.**
- Head: the file has 18 tests and 552 expectations (538 + 14), none failed. In the new test: while held, nothing is queued, none of the three probed functions is called and the head stays unrequested, also after "Compute" and 600 ms; once free, the runner is given two requests (the stage's cheap and shuffle parts, and the analyst's shuffle part), all three actions `normalization-ruv-diagnostics` of stage `before`; still no probed call and no log line; nothing more is asked afterwards.
- Base + file: the other 17 tests pass (538 expectations). The new test fails: the probe records `computeWorkflowDiaRuvDiagnosticsAction` in the application at the first look, the head is marked requested, the "Compute" press computes there as well, and once free nothing is queued (the expectations on the count, the operations, the parts and the stage fail; the one on the head's key passes). No error is expected: the in-process route catches its own failures.
- `test-kit316-ruv-diagnostics.R` is not in the request (nothing it reads changed).
- With the same request, as a repeat (L2: what KIT-314 changes before it lands): `test-omic-design-module.R` on the head alone, after the merge of origin/kit-314 32bd37bd6 (its 014fa2f94 refreshes that file's and `test-prot-04b-design-server-shared.R`'s stored UI digests; no `R/` file and no run copy changed). Prediction: the status it has on KIT-314's own head. The request runs both sides for both files (one request, no further job); that file's base side is the tree of c5e9531fb, without KIT-314, and is not read (base + file 9ab600f2c).

**Not predicted with confidence (never run):** `invalidateLater` under `testServer`'s clock (`session$elapse`), and the order in which the two waiting observers request once free (the test reads the two requests as a set).

One correction pass if a prediction fails; a mechanics failure with no result is re-sent under VAL-54.

## M1. On-disk audit F-03: the peak memory of the diagnostics action after a run, at the KIT-086 large size (committed before the request `kit316-s-memory-1`)

**What is measured** (`sim/k316_action_memory.R`; one runner job, one process, generated data, the lipidomics route): 200 samples, two assays of 20,000 features, 30 % of the features with 15 % of their values missing (KIT-086's declared pattern); the RUV step as the worker runs it (supplied controls, 900 per assay, k = 1), then the worker's action `lipid_ruv_diagnostics` after the run: the cheap part, the shuffle part as the tab requests it and as the analyst's "Compute" requests it. Per step: seconds, the process's resident peak since a reset before the step (with the resident memory at the reset), R's own peak, and the statuses. No diagnostic value is written.

**What it is not.** Not the KIT-086 journey (that ran the whole GUI and worker under a systemd slice on the laptop and read the slice's anonymous memory; its normalisation step peaked at 3.94 GiB): this is the action alone in a plain R process, with the RUV step in the same process as its like-for-like neighbour. Not counted evidence.

**Predictions.** The script finishes; every step has a status. The shuffle part as the tab requests it is above the automatic size limit (complete features x samples squared), so it returns statuses and computes no shuffle. No number is predicted for the peaks. Reading rule, fixed now (the audit's): no code change unless a diagnostics step peaks above the RUV step beside it; if one does, it is reported with the figures and nothing is changed without the coordinator.

**Stated uncertainty.** The reset of the resident peak (`/proc/self/clear_refs`) may be refused on the runner; `rss_reset` then says so and the resident peaks are peaks since the start of the process, with R's own peak per step still valid. The requested shuffle part at this size may run for an hour or more (the limit of the job is 240 minutes); if it is stopped the row is missing and the earlier rows stand.

**Budget.** One job, at most 4 hours (16 core-h), expected about 1.5 hours (6 core-h); on the simulator line, where the timing runs of ticket 5.2 are.


## E15. Repeats on the head after the F-01 repair and KIT-314's N-10 change, and the one correction of E13 (committed before the request `kit316-l-repeat-1`)

**Head.** The commit that holds this text: kit-316 with origin/kit-314 d2978e775 merged (79a153368), the F-01 repair (867a417b2) and the test-only line below. Head only; the record to read against is E13's own run 47492537778 at 11d432439 (before all three) and, for KIT-314's files, its record at 001e3a5e.

**Why now, and why these files.** E13 ran before the F-01 repair. The repair changes one thing: on a managed proteomics session, while another module's action holds the application (the tab's figures are such an action), the diagnostics are no longer computed in the application; they are requested from the worker once it is free, on a 500 ms timer. So every test file that drives the proteomics normalisation server is repeated, except two (below). KIT-314's N-10 change is repeated in the files it changed and their light neighbours. The engineering line holds 6.1 core-h; this request is sized at about 5.1 (one shard, about 66 minutes of tests).

**Files (16).**
- F-01 (10): `test-prot-norm-worker-figures.R`, `test-kit266-limpa-combined-qc-figure.R`, `test-kit259-pearson-histogram-figure-failure.R`, `test-kit259b-second-correction.R`, `test-kit252-managed-failure-text.R`, `test-omic-norm-module.R`, `test-prot-05b-norm-module-contracts.R`, `test-prot-05c-norm-module-seams.R`, `test-prot-05d-norm-module-characterization.R`, `test-workflow-server-shared.R`.
- The correction of E13 (1): `test-kit261-norm-run-button.R`, with one line added in the "G2, G3" test (lipidomics and metabolomics): the operations named `<prefix>_ruv_diagnostics` are left out of the list before its first entry is read. Test-only; the product is not changed.
- KIT-314 N-10 (5): `test-kit314-batch-classic.R`, `test-kit314-batch-trx.R`, `test-kit314-batch-audit.R`, `test-kit313-first-pass-cap-and-check.R`, `test-kit313-replay-091-records.R`.

**Not repeated, for the budget (reported to the coordinator).** For F-01: `test-prot-norm-core.R` (36 minutes; fails on the base in 387 expectations) and `test-gui-entry-proteomics.R` (18 minutes; fails on the base in 116). For N-10: `test-kit129-run-path.R` (27 minutes; holds KIT-314's new N-12 test), `test-kit200-prot-da-no-value-proteins.R`, `test-trx-ruv-designs.R`, `test-prot-ruv-factors-in-model.R`, `test-workflow-analysis-record.R`. `test-kit316-ruv-diagnostics-panel.R` ran on the repaired head in E14.

**Predictions.**
- The ten F-01 files: the status and counts of E13 (71, 210, 85, 90, 72, 440, 0, 82 and 226 expectations, all `ok`; `test-omic-norm-module.R` 550 passed and 89 failed, the same failures).
- `test-kit261-norm-run-button.R`: `ok`, 105 expectations (103 + the 2 corrected).
- The five KIT-314 and KIT-313 files: `ok`; `test-kit314-batch-audit.R` 90, `test-kit313-first-pass-cap-and-check.R` 250, `test-kit313-replay-091-records.R` 26 as at 001e3a5e; `test-kit314-batch-classic.R` and `test-kit314-batch-trx.R` with more expectations than the 52 and 37 at 001e3a5e (KIT-314's N-10 guards; its own run of them is not recorded on its branch yet, so no count is predicted).

**Not predicted with confidence.** Where a test opens the proteomics normalisation tab on a managed session while the figures hold the application, the diagnostics were computed in the application before the repair and now wait for a timer that a test does not advance. A list of actions, a log or a count captured there may differ from E13 (fewer in-process lines, or a request that arrives later). Such a difference is this ticket's and is analysed before anything else is sent. If it is a hard-coded list in a test, it is corrected under the rule of outcome item 9; if the product does something the repair did not intend, the repair is corrected. One correction pass.

**Budget.** About 5.1 core-h on the engineering line, which brings it to about 123 of 124. Nothing further can be sent on that line after it.

## E16. ONDISK F-02 follow-up after taking staging: `control_ids` travels as a saved list (coordinator, 2026-12-05; written before any request; NOT SENT: the engineering line does not hold it)

**Bounded item.** The coordinator: ondisk-f02 is in v0.9-staging (499bdf5a); when kit-316 takes staging, by merge, (1) add `control_ids` to `WORKFLOW_SUPPLIED_LIST_PARAMETERS` and (2) add one test, a managed diagnostics request with 2,000 control ids, after `test-ondisk-f02-request-path.R` P1. Files: `R/utils_workflow_execution.R` (one name and its comment), `tests/testthat/test-kit316-ruv-diagnostics-panel.R` (one test). Exit: the fail-first pair below as predicted.

**Merge.** origin/v0.9-staging 3c77d97e9 into kit-316 (448269905), a normal merge, no conflict. It brings the supplied-list transport (`R/utils_workflow_execution.R`), one line of `helper-workflow-omics-worker.R`, the two `test-ondisk-f02-*.R` files and ledger rows. KIT-314 is not in staging yet.

**Change.** `WORKFLOW_SUPPLIED_LIST_PARAMETERS` gains `control_ids`. Nothing else: the controller's stash, the worker's resolve and the size bound all read that vector; the diagnostics action already takes the list as characters; an absent list stays absent. By search, `control_ids` is a request parameter of the diagnostics alone.

**Test** ("F-02 a managed diagnostics request with 2,000 control ids ..."): the lipidomics route, stage `before`, the cheap part (D5 reads the list); the fixture's 140 controls, one identifier with a non-ASCII letter and pads to 2,000. Through `runWorkflowAction` with an application and a stand-in for the service launch, as P1: the file the worker is launched with holds `supplied_list`, `sha256`, `count` (2,000) and no identifier; the controller's own request keeps the identifiers; the worker's entry point runs that file; the product equals the in-process product of a twin project (`assays`, stage, part, scale, control list); D5 finds 70 usable controls in the first assay.

**This is the first test that runs the diagnostics action through the worker's entry point** (`workflowWorkerMain`); the earlier ones call the action in process or give a stub runner.

**Request, when the line allows** (`kit316-m-f02-1`): the panel file, head against base + file (the tree of the merge 448269905 with the head's test file).

**Predictions.**
- Head: 19 tests, 566 expectations (552 + 14), none failed.
- Base + file: the 18 earlier tests pass (552). The new test passes its first expectation and then stops with an error at submission, "unsupported execution parameters" (the 2,000 identifiers are about 128 KiB against the 64 KiB bound): 553 passed, 1 error.
- The two `test-ondisk-f02-*.R` files, if they are added to the request: the status they have on staging (not seen by me).

**Not predicted with confidence (never run, written without R).** The service stand-in and the acceptance for a product-only action (P1 is a state-producing step with a completion context; this action has none); whether D5's usable count stays 70 with identifiers the data do not hold. A failure in those mechanics with no result is an instrument defect of the test (VAL-54).

**Budget.** About 1.9 core-h for the pair (two jobs). The engineering line stands at about 123 of 124 after E15, so this is not sent until the coordinator decides the line.

### E16, addendum before the send (coordinator, 2026-12-05, ledger VAL-628: the engineering ceiling is 170 core-h; the staging merge was allowed)

Request `kit316-m-f02-1`: head = the commit that holds this text (the successor of a535f515d; nothing under `R/` or `tests/` differs from it), base + file = cf77379b6 (the tree of the merge 448269905 with the head's panel test file; the two sides differ in the one name of `WORKFLOW_SUPPLIED_LIST_PARAMETERS` and its comment). Files: `test-kit316-ruv-diagnostics-panel.R`, `test-ondisk-f02-request-path.R`, `test-ondisk-f02-supplied-list-transport.R`; `MULTISCHOLAR_TRX_MANIFEST_NOTE=1`. Predictions as E16; for the two ondisk files: `ok` on both sides with the same counts (their counts on staging are not known to me). A mechanics failure of the new test with no result is re-sent under VAL-537 after one correction of the test. Projection: about 2.1 core-h, to about 125.8 of 170.

## E17. The files not repeated in E15, on the head after the staging merge (committed before the request `kit316-n-rest-1`)

**Head** as E16's addendum (kit-316 with staging 3c77d97e9, origin/kit-314 d2978e775, the F-01 repair and `control_ids` as a saved list). Head only; read against run 47492537778 (E13, head 11d432439) and KIT-314's own pass of its N-10 change (its run 47493383381).

**Files (7), three shards.** For F-01: `test-prot-norm-core.R`, `test-gui-entry-proteomics.R`. For KIT-314's N-10 change: `test-kit129-run-path.R`, `test-kit200-prot-da-no-value-proteins.R`, `test-trx-ruv-designs.R`, `test-prot-ruv-factors-in-model.R`, `test-workflow-analysis-record.R`. `MULTISCHOLAR_TRX_MANIFEST_NOTE=1`.

**Predictions.**
- `test-prot-norm-core.R`: failed, 1503 passed and 387 failed, the failures and messages of E13. `test-gui-entry-proteomics.R`: failed, 77 and 116, the same.
- `test-kit129-run-path.R`: `ok`, 831 expectations and 1 skipped (825 in E13 and KIT-314's N-12 test, as in its run).
- `test-kit200-prot-da-no-value-proteins.R` 538, `test-trx-ruv-designs.R` 373, `test-workflow-analysis-record.R` 353: `ok`, the counts of E13. `test-prot-ruv-factors-in-model.R`: failed in the same 3 named expectations, 309 passed.

**Not predicted with confidence.** The staging merge changed how every worker request's file is written (the supplied-list transport). These files run managed steps with supplied lists (`ruv_control_ids`, `protected_features`); a difference there would be the transport's or the merge's and is analysed before anything is corrected. In `test-prot-norm-core.R` a count or a log line could differ where a test opens the normalisation tab while another action holds the application (the F-01 repair); as E15.

**Projection.** About 95 minutes of tests in three jobs, about 8.4 core-h, to about 134 of 170.

## M2. On-disk audit F-03, second measurement: R's used memory at each reset and a fresh shuffle inside the action (coordinator, 2026-12-05, ledger VAL-628; committed before the request `kit316-s-memory-2`)

**Why.** Run 47493307915 (M1) left two things open: whether the higher resident start of the diagnostics steps is live objects or memory R had freed, and the peak of a fresh shuffle inside the diagnostics action (after the run the action read the run's saved estimate; that was read from the code and the 18 seconds, not measured). The coordinator: one more run of the same script, extended; no code change for it; the implementation audit judges F-03.

**What changed in the script** (`sim/k316_action_memory.R`; evidence tooling only). A column `gc_start_mb`: what R holds in use at each reset, after a full collection. The action is now also run **before** the RUV step, where no estimate is saved: the cheap part, the shuffle part as the tab asks, and the shuffle part as "Compute" asks, which runs a fresh shuffle inside the action. Each D3 status carries `d3_saved_estimate`. Order of steps: project; before: cheap, shuffle, shuffle requested; the RUV step; after: cheap, shuffle, shuffle requested. Same data, same seed, same size as M1.

**Predictions.**
- The script finishes; all eight steps have a row and a status; the resident reset takes.
- Before the run, the shuffle part as the tab asks returns `not_computed_size` for D3 and D4 in both assays in a few seconds (14,000 features measured in every sample by 200 samples squared is 5.6e8, above the automatic limit of 2e8), and computes no shuffle.
- Before the run, "Compute" gives D3 and D4 `ok` in both assays with `d3_saved_estimate=FALSE`, and takes about as long as the RUV step took in M1 (1705 s; between 800 and 2600 s), because both run the same count estimate once per assay.
- After the run, both shuffle requests give D3 `ok` with `d3_saved_estimate=TRUE` in about 20 seconds each, as in M1; the cheap part as in M1.
- The RUV step: about the seconds and peaks of M1 (1705 s; resident peak about 1.9 GB if it starts near 0.93 GB; it now starts after three diagnostics steps, so its start may be higher).
- No number is predicted for the peaks of the diagnostics steps or for `gc_start_mb`.

**Reading, fixed now.** For each diagnostics step, beside the RUV step: the resident peak, R's own peak, and each minus its start (`rss_start_mb`, `gc_start_mb`). If `gc_start_mb` before the after-stage steps is near the value before the RUV step, the higher resident start of M1 was memory R had freed; if it is higher by about the difference in resident start, it is live objects. Reported with the figures; nothing is changed (the coordinator's ruling); the audit judges.

**Budget.** One job, about 70 minutes (4.7 core-h), limit 240 minutes; on the simulator line (54.27 of 405 before it).

## E18. The batch options' diagnostics: D1's cost clause, D7 and D6 after `batch_in_model` and `groups_all_features_batch`, T12 (committed before the request `kit316-o-batch-1`)

**Bounded item** (ticket 3.3 D1, D6, D7; 3.5 last row; 3.6 D1; section 9's caption; T7, T12). Outcome: after a run of one of KIT-314's two batch designs D7 describes the model the test fitted (the batch, or the factors with the batch) and D6 the estimated factors alone; D1 tells the layout's cost of the batch in the model only while the batch options are offered; T12 exists. Files: `R/func_ruv_diagnostics.R` (`computeRuvDiagnosticsOfRun` only), the three run-input builders (one field each; the classic builder's tested matrix for a design without factors), `R/mod_omic_norm_ruv_diagnostics.R` (sentences, caption), `R/utils_omic_gui_config.R` (seven draft texts), the two KIT-316 test files. Not touched: `ruvDiagD1`, `ruvDiagD6`, `ruvDiagD7` and every RUV or DA function. Exit: the pair below read against these predictions.

**What the code does.** Each route's builder sets `run$batch_in_model` when the state's declaration names `ruv_batch_column`. With it, and a declared batch in the design, `computeRuvDiagnosticsOfRun` gives D7 the factors (if any) with the batch's indicator columns as terms, without the random-factor reference and without the shuffled-data noise value; D7's value gains `batch_in_model`, `k` (the factors among the terms) and per pair `layout` (the batch's overlap on all samples, D1's number). D6 is called on the factors alone, as before. A run without the flag returns exactly what it returned (no new field).

**A defect of this ticket's own code, found by reading and repaired with it.** On the classic proteomics route a new design without factors (`none`, a rule that found no factor, now also `batch_in_model`) stores no second matrix; the builder read `args$ruv_uncorrected_quant`, which is NULL there, and indexed it. By reading, the after stage then failed with a message in place of D2 to D5 (ticket 3.5: "`none`: after a run, D2 to D5 on the normalised values"). Not reproduced before this request: R is not run on the laptop, and no earlier test ran `none` through the proteomics action. The builder now reads the state's own table, which is what the test reads (`resolveProtRuvModelInput`). The new proteomics test runs `none` first, so the base side shows whether the defect was real.

**Request** `kit316-o-batch-1`: head (the commit that holds this text and the code) against base + file (the tree of 874291992 with the head's two KIT-316 test files). Files: `test-kit316-ruv-diagnostics.R`, `test-kit316-ruv-diagnostics-panel.R`, and the two dependents the search names (`test-kit261-norm-run-button.R`, `test-prot-norm-worker-figures.R`: they run the diagnostics actions and list their operations). `MULTISCHOLAR_TRX_MANIFEST_NOTE=1`. One shard.

**Predictions, head.**
- `test-kit316-ruv-diagnostics.R`: `ok`, 416 expectations (393 + 23 of the new T7 test).
- `test-kit316-ruv-diagnostics-panel.R`: `ok`, 666 expectations (565 + 24 sentences and caption, 34 T12, 15 lipidomics, 16 proteomics, 12 transcriptomics).
- `test-kit261-norm-run-button.R` `ok`, 105; `test-prot-norm-worker-figures.R` `ok`, 71: no operation and no count changes.

**Predictions, base + file.**
- The unit file: `failed` in the new T7 test alone (several expectations and then an error where a number that does not exist is formatted); the 393 earlier expectations pass.
- The panel file: `failed`. The 565 earlier expectations pass. T12 passes whole (34): it is a guard, the shipped gates hold on the base too. The sentences test stops with an error at the first new text (`diag_d1_cost` is absent) after 2 passes. The lipidomics and transcriptomics tests fail without an error: D7 is "no terms" under `batch_in_model` and the factor alone (`q` = 1) under `groups_all_features_batch`. The proteomics test stops with an error in its `none` half, the action's own message (a subscript out of bounds, or an attribute set on NULL), after 1 pass; if instead `none` passes there, the defect above was not real and the test fails at `batch_in_model`.
- The two dependents: as on the head.

**Not predicted with confidence (written without R, never run).** Three new route-level runs: a batch design through `runWorkflowOmicsReferenceRuv` (lipidomics), `computeDIAReferenceNormalization` (proteomics, the checkpoint fixture with every run its own unit) and `runTrxReferenceRuvs` (the corpus design with its batch column). KIT-314's own tests run these designs at function level only, so a refusal or a missing field in a route run would be seen here first; if it is the test's mechanics (a wrong parameter list, a fixture the route refuses), it is an instrument defect (VAL-54): one correction and a re-send. If it is a route's own failure under a batch design, it is KIT-314's and is reported, not worked around. The exact layout value in proteomics (1.00, balanced) and the three-batch `q` in transcriptomics rest on the fixtures as read.

**Choices that need the coordinator's eye (recorded in the outcome).** With the batch among the terms D7 shows no random-factor reference and no shuffled-data noise value: the ticket defines both for factors alone, and says of batch terms "exact from the layout", which is the `layout` value shown. Seven new draft strings join the owner's list.

**Projection.** Two jobs of about 40 minutes: about 5.3 core-h. Engineering line: 125.73 now, E17 running (about 8.4), so about 139 of 170 after both.

## L3. The harness items on the landed head: arm 65, the reference arms 51, 52 and 17, the reference arms' medians (committed before the requests `kit316-s-lc-s1-4` to `-s4-4`)

**What this is.** KIT-314 landed (merge 9c44a281, staging 61a21c02; merged here as 25635cef7, run copies re-pinned, hashes unchanged). The harness items held for it are written: evidence tooling only, nothing under `R/`. The four requests are the parse check and the lifecycle **on the landed head with arms 64 and 65, D6 and the batch options: the lifecycle of record if every check passes.** Blind as before (`K316_REDACT=1`); not counted evidence; simulator line.

**What changed in the run copies.**
- **Arm 65** (all four): the after stage of arm 51 (the declared batch in the model, no factors; keys `a51.`) and of arm 52 (the factors of all features with the batch in the model, estimated as KIT-314's arm 52 estimates them; keys `a52.`), each given to the after stage as the route's builder gives a batch design (`batch_in_model`; the control list is the oracle's). Statuses instead of values: the declaration the package refuses (`assertProtRuvBatchEstimable`: `a51.refused.status`, no value at all), k = 0 (`a52.same_as_a51.status`), an arm 52 the harness or the package refuses (`a52.refused.status`; in lipid/metab per assay). The row stays `ok` in those cases (as arm 63's degraded list).
- **Reference arms 51, 52, 17:** they are KIT-314's arms of a declaration cell and run when `K124_ARMS` names them; the lifecycle and the counted requests name 1, 2, 7, 8, 17, 31, 51, 52 and 61 to 65.
- **The reference arms' medians (ticket 5.1), column `se`** on the `full` row of every arm whose test is limma's: over the features tested by the arm and by arm 1, the median ratio to arm 1 of the unmoderated standard error (`se`), of the moderated one (`se_mod`: the test's own `stdev.unscaled` times the square root of its posterior variance) and of the 95 % interval's half-width (`half`: the moderated one times qt(0.975, the test's total degrees of freedom)), with `n`; and over the features measured in every sample the smallest and largest ratio of the unscaled standard errors (`unscaled_lo`, `unscaled_hi`, `complete_n`), which is A3's comparator of D1's factor for arm 51. They are read from the fit the package's test returns (`fit.eb`) for the scored comparison; lipid/metab per assay and per comparison.
- **Engineering choices, recorded.** (1) Transcriptomics writes no `se`: its test is edgeR's quasi-likelihood F test, which has no `stdev.unscaled` and no posterior-variance standard error; ticket 5.4 A3 states the same of D7, which is description only there. This departs from 5.1's "each reference-arm row" and is reported. (2) In limpa the standard errors are the weighted fit's (the test's own), so the unscaled ratio is not a quantity of the layout alone there: see the note for the freeze below. (3) Under the redaction the column keeps its keys without values, so the lifecycle can see that a value was computed.
- `k316_lifecycle.R`: the complete set runs arms 1, 2, 7, 8, 17, 31, 51, 52, 61 to 65; four new checks (three in transcriptomics).

**Predictions.**
- Parse: the R files of `sim/` parse; the dry runs apply 30 (classic: 16 + 14), 25 (limpa: 14 + 11), 23 (transcriptomics: 13 + 10) and 41 (lipid/metab: 19 + 22) edits and the patched texts parse. Checked locally by the splice emulation and bracket balance only.
- Lifecycle: **89 checks in classic, limpa and lipid/metab, 88 in transcriptomics, all passing.** The 85 of L2 as they were. New: arms 17, 51, 52 and 65 run on S8 for the five runs and on no other cell of the set; every `ok` arm 65 row on S8 holds the statuses of D2, D5, D6 and D7 for arm 51 in every assay and, for arm 52, the same or the status that says why not; every `ok` row of the reference arms holds `n`, `se`, `se_mod` and `half` in every assay; arm 51's `ok` rows hold `unscaled_lo`. Transcriptomics: the column `se` is blank on every row.
- Expected statuses that are not failures: arm 51's D6 is `no_terms` (it has no factor); `a52.same_as_a51` where E = 0; D7's random-factor reference is absent for both (the batch is among the terms).

**Stated uncertainty, not a prediction.** Nothing here has run: arm 65 in any script; the attribute that carries the standard errors from each test to the row loop; whether the limpa route's DA result holds the fit under `contrasts_results$fit.eb` with the proteins' ids as row names; whether the lipid/metab package route returns the fit per assay. A crash or a missing key is an instrument defect of the run copy: read from `lifecycle-<s>-crashes.tsv` and the checks, corrected once, re-sent (VAL-537, at most three, each recorded). A failed direct-call comparison, a moved fingerprint or a wrong seed is a finding and is reported before any correction.

**A note for the section-5 freeze (not decided here; science-bearing, goes to the coordinator).** A3 for D1 asks that D1's factor equal arm 51's unscaled standard-error ratio to arm 1 within 1e-8 on the features measured in every sample. In classic and lipid/metab both fits are unweighted, so the ratio is a number of the layout alone and the mark can hold. In limpa the test fits with precision weights that are estimated under each model, so the two unscaled standard errors differ feature by feature and the mark cannot hold at 1e-8 for a reason that is the comparator's, not D1's.

**Budget.** About 1.5 to 3 core-h per script, at most 10 in all, on the simulator line (54.27 recorded; M2, run 47509303683, is open).

### L3 addendum (committed before the re-send `kit316-s-lc-s4-5`): the lipid/metab lifecycle that gave no result

Runs 47513663931 (classic), 47513666710 (limpa) and 47513668986 (transcriptomics) were as L3 predicted: parse `ok` with 30, 25 and 23 edits; 89, 89 and 88 checks, none failing. Run 47513671634 (lipid/metab) gave no result: the parse check passed (41 edits), and then every start of the run copy stopped before its first run at the script's own start-up check, `checkSharedKernels()`: "lipid/metab sharing check failed: kernel_lipid_equals_metab". That check compares the lipid kernel's table with the metabolomics kernel's by `identical`; this copy's new attribute (the fit's standard errors, carried on the lipid kernel's table to the row loop) made the two objects differ. The columns compared are the same as before; no value of a test changed. An instrument defect of the run copy (L3's stated uncertainty named this attribute), with no result: nine of the twelve checks written are the consequences of the stopped starts.

**Correction (one).** One more anchored edit in `k316_s4.R`: the script's comparison reads the lipid kernel's table without that attribute. The check itself, its other comparisons and its stop stay as they are. No other place in the four scripts compares a table that carries the attribute by identity (read: the other comparisons take columns).

**Re-send** `kit316-s-lc-s4-5` (VAL-537, re-send 1 of at most 3; lipid/metab alone, head = the commit that holds this text). **Predictions:** parse `ok`, lipid/metab 42 edits (19 + 23), the other three as before; the lifecycle 89 checks, all passing, as L3 lists them. If it passes, the four lifecycles of record are 47513663931, 47513666710, 47513668986 and this run; the three that passed are not repeated (the commit changes `k316_s4.R` and records only).

**Budget.** About 2 core-h; simulator line 65.27 recorded before it.

## S5. The section-5 freeze, part 1: the simulators (written before any counted request; committed before the lifecycle of record was read)

**Status.** This fixes cells, runs, arms, seeds, the coverage of the marks, the three derivations and the simulator predictions. It changes nothing after the first counted request. **Part 2 (public sets: the units run, the evidence table's classes, PB1 to PB8, P-R13, PB-D7 as the ticket writes them) is written before the first public request**; no public request precedes it. Open points that need the coordinator's word before the cells they touch are sent are marked **[open]**. Everything not restated here is as ticket 5.3 to 5.6 and as frozen earlier in this file (P-R13's denominator, D2's share, L1 addendum B 1 and 2, L2's "facts that changed").

### S5.1 Cells, runs, arms, seeds

Seed = 100000 + 10000 x cell index + run; an arm's stream = seed x 100 + arm. `K124_ARMS` of every counted request: 1, 2, 7, 8, 17, 31, 51, 52, 61, 62, 63, 64, 65. A cell runs of these: **plain cells** 1, 2, 7, 8, 61, 62, 63; **H65** also 31 and 64; **declared-batch cells** (S8, BP25, BP50, BU, BC, BM) 1, 2, 7, 17, 51, 52, 61, 62, 65 and no arm 8 or 63; **BN, BA** 1 and 61.

| Class | Cells | Runs | Main block | Correction block |
|---|---|---|---|---|
| null pools | C3, CR, S13 | 500 | 2,001-2,500 | 3,001-3,500 |
| centre | C0 | 500 | 2,001-2,500 | 3,001-3,500 |
| nothing unwanted, half missing | S14 | 300 | 2,001-2,300 | 3,001-3,300 |
| strength | T025, T05, T1, S1, S4, S7 | 300 | 2,001-2,300 | 3,001-3,300 |
| strength, single-cell stratum of KIT-313 | C1 | 300 | 3,001-3,300 | 4,001-4,300 |
| tied to the groups | C5, S3, S11, R6N12 | 300 | 2,001-2,300 | 3,001-3,300 |
| global null with a factor | C4 | 300 | 2,001-2,300 | 3,001-3,300 |
| three and more groups, single-cell strata of KIT-313 | C7, G6 | 300 | 3,001-3,300 | 4,001-4,300 |
| three and more groups, single-cell stratum of KIT-313 | G4 | 300 | 4,001-4,300 | 5,001-5,300 |
| first pass failing | H65 | 300 | 2,001-2,300 | 3,001-3,300 |
| declared batch | S8, BP25, BP50, BU, BC, BM | 300 | 2,001-2,300 | 3,001-3,300 |
| rule only | BN, BA | 20 | 2,001-2,020 | 3,001-3,020 |

- **Why these blocks are free.** KIT-313 uses runs 1 to 1,500 on every cell that is not a single-cell stratum (setting 1-1,000, acceptance 1,001-1,500, held-out 1-500) and 9,001-9,020 for its pilot and probes. KIT-314 uses 1 to 1,000 (limpa 21 to 1,020; `kit-314/cells-and-seeds.md`, `counted-shard-plan.md`) and 9,001-9,020. This ticket's pilot and lifecycles used 9,101-9,120 on their cells; those runs are seen (blind) and never counted. The new cells (indexes 43 to 47) are this ticket's alone.
- **C1, C7, G4, G6: closed by the ticket's rule (amended 2026-12-05, before any counted request; this bullet first read "[open]" with a proposal of 9,201-9,500 and 9,601-9,900, because no table of KIT-313 stated its ranges).** KIT-313's seed table is fixed (ledger VAL-617 and VAL-631; `kit-313/seed-table.tsv` on origin/kit-313-validation, sha256 8c5b556b...): setting 1 to S and acceptance S + 1 to S + A with S 1,500 and A 662 for C1, C7, G4 and G6 in every script, and S 2,500, A 1,203 for G4 in lipid/metab. Its plans end at run 2,162 for the four cells and at 3,703 for lipid/metab's G4 (`plan-setting.tsv`, `plan-acceptance.tsv`); no other cell of this ticket passes 1,500 there. By the ticket (5.3: the first 500 above the next full thousand beyond that range, the correction block the 500 after a gap of 500): C1, C7, G6 main 3,001-3,300 and correction 4,001-4,300; G4 main 4,001-4,300 and correction 5,001-5,300. G4's block is one block for the cell in every script ("fixed per cell"), set by its longest range. All below 9,001. If KIT-313 later lengthens a range into one of these blocks, that is reported at once and the coordinator decides (the ticket's last clause).
- **Cell indexes.** Classic, transcriptomics, lipid/metab: C0 0, C1 1, C3 3, C4 4, C5 5, C7 7, S1 8, S3 10, S4 11, S7 14, S8 15, S11 18, S13 20, S14 21, H65 22, G4 23, G6 24; limpa's S-cells and later are shifted by 3 (S8 18, H65 25). In every script: BP25 32, BP50 33, BU 34, BC 35, BM 36, BN 37, BA 38, T025 43, T05 44, T1 45, CR 46, R6N12 47.
- **Scripts.** Classic, transcriptomics and lipid/metab run every row (8,940 cell-seeds each). Limpa runs C0, C3, CR (500) and C5, T05, R6N12, S8, BU, H65 (300): 3,300.
- **A run's own class is a request detail:** the scripts take one run count for cells named C... and one for the others, so every request names cells of one run count and passes it twice.
- **Counting rules.** A relabelled layout left with one batch level (BP25, BP50): the run is counted, its class is "not applicable", reported per script and cell, never redrawn (L1 addendum B 2; expected 0.65 runs of 300 at BP50). A refused arm 7, 51 or 52 is scored by the scripts as arm 1 and has no `se`; the after diagnostics of a refused arm are statuses. A crashed row is reported and is in no denominator. The denominator of a mark is the runs in which the diagnostic returned a value (ticket 5.4).

### S5.2 Coverage of the marks, by script (a mark whose cells or instrument a script does not have is "not checked" for that script's omic; nothing is carried over)

| Mark | Cells | classic | limpa | transcriptomics | lipid/metab (per assay, the worse) |
|---|---|---|---|---|---|
| A1 D2 one-feature law | C3, decoy layout | yes | yes | yes | yes |
| A1 D2 set level (median; share), D4 decoy column | C3, CR | yes | yes | yes | yes |
| A1 D5, oracle controls | C3, CR | yes | yes | yes | yes, on the 5 standards per assay (the share moves in steps of 0.2) |
| A1 D3 largest pattern | C3, S13 | yes | C3 only (500: above the floor of 400) | yes | yes |
| A1 D6 of arm 7 (joint correlation) | CR, runs with a factor | yes | yes | yes | yes |
| A1 D7 overlap of arm 7 | CR, runs with a factor | yes | yes | computed, not judged (5.4: D7 is description only there) | yes |
| A2 D3 | C0 | yes | yes | yes | yes |
| A2 D2, D4 | S8 | yes | yes | yes | yes |
| A2 D5 | R6N12 | yes (derived 1.00) | yes (derived 0.96) | yes (derived 1.00) | **not checked** (derived 0.86, below 0.90; S5.3 ii) |
| A2 D7, arm 64 | H65; C0 and C1 for arm 7 | yes | H65 and C0 (no C1) | computed, not judged | yes |
| orders: D3 along T025, T05, T1, C0 | | yes | **not checked** (T05 and C0 only: fewer than three cells) | yes | yes |
| orders: D2 along S8, BP25, BP50 | | yes | **not checked** (S8 only) | yes | yes |
| orders: D5 and D6 along C0, C5, S3 | | yes | **not checked** (C0, C5) | yes | yes, D6 and D5 (D5 on 5 standards: the share moves in steps of 0.2, so cell medians can tie; tied medians are not a reversal) |
| A3 D1 against arm 51 | S8, BC, BM | yes | **not checked** (VAL-633 (2): the weighted fit; S8 only); arm 51's unscaled ratio is reported, median and range | **not checked** (VAL-637 (2): edgeR's test has no standard error of this form); D1's factor is reported, median and range over the runs | yes |
| A3 D3 noise term | C3, T025, T05, T1, C0 | yes | C3, T05, C0 | yes | yes |
| A3 D3 overlap | C0, C5, S3 | yes | C0, C5 | yes | yes |
| A3 D7 against the moderated ratio, arms 7, 8, 31, 51, 52 | cells of 6 or more per group | yes | yes (without the weights, labelled) | description only (5.4) | yes |
| A3 D8 | S3, R6N12; C3, CR; sign units | yes | R6N12, C3, CR (no S3) | yes | **not checked** (5 controls: D8 is never computed) |
| A4 D3 cannot tell C5 from C0 | C0, C5 | yes | yes | yes | yes |
| A4 D5, degraded list | C3; C0 reported | yes | yes | yes | **not checked** (no 40 + 10 list; arm 9's standards are another instrument) |
| A4 D8, degraded list | C0 | yes | yes | yes | **not checked** |

Cells of 3 per group (A3's "reported beside"): S1, S11, S13, G4, G6. D8's sign units: every cell by script that runs arm 8 and arm 63 (the plain cells and H65), listed with the result; a unit enters when arm 8's mean FDP differs from arm 1's by more than 0.02.

### S5.3 The three derivations (from the generators' parameters and the statistics' definitions; no simulator result was read)

**(i) How the factor relates to the groups, to the decoy layout and to S8's batch.**
- Classic: the factor's score is the residual of a normal draw on a basis that holds the group model, the batch step (S8) and the earlier factors, scaled; so its correlation with the scored contrast is exactly rho and with S8's batch step exactly 0. The decoy layout (each group in two halves) is **not** in that basis: the decoy indicator lies in the space left by the groups (10 dimensions at 12 samples) and the score is a random direction of it, so the squared correlation is Beta(1/2, 9/2) with mean 0.10 and the 95 % point of the correlation is 0.60. The decoy layout is therefore a chance case in C0 as in C3 (exceedance expected at 5 %, not near 0); only the tie to the groups is fixed at 0. CR: the score is a scaled normal draw, so its tie to the groups is random too (squared correlation Beta(1/2, 5) on 12 samples, mean 1/11).
- Limpa: every cell draws the score without the orthogonalisation; the tie to the groups is rho in expectation and random run by run, in C0 as in CR. The "tie fixed at 0" cells of 5.4 do not exist there: P8 is not read for limpa.
- Transcriptomics: scores are residuals on the group model (exact 0 or rho); in S8 the batch step replaces the factor, so S8 holds no other factor (P6's reason does not apply; S8's D3 after the batch is removed is a null case there).
- Lipid/metab: the factor is the residual on the groups (exact); the drift follows the run order and is tied to nothing exactly (recorded per run as `drift_group_cor`); S8 is drift plus step, no factor; strength is the whole unwanted part's (shared by the components).
- S8's layout, every script: 4 and 2 of one group against 2 and 4 of the other in the two batches, so the batch indicator's correlation with the contrast is 1/3; BC 5 and 1 against 1 and 5: 2/3; BM six batches of two, one sample of each group: 0. **D1's factor for the scored comparison is 1 / sqrt(1 - r^2): 1.0607 in S8, 1.3416 in BC, 1.0000 in BM**, with 1, 1 and 5 degrees of freedom spent. BP25 and BP50 change the labels, so the factor is that of the realised labels, run by run.

**(ii) D5's detection probability** (`d5-detection-derivation.py`, output `d5-detection-derivation.txt`: the share of controls with p < 0.05 and its rule-L level drawn from the classic generator's parameters, residual variance 0.25 / chisq(4), loading variance 3 times the median residual variance, two groups; 200 draws per row, 600 for five controls, so a rate near 0.9 carries a standard error of 0.02).

| Controls | Per group | rho | Score | Detection | Read for |
|---|---|---|---|---|---|
| 50 oracle | 12 | 0.6 | orthogonalised | 1.00 | R6N12 classic, transcriptomics: the A2 mark applies |
| 50 oracle | 12 | 0.6 | free draw | 0.96 | R6N12 limpa: applies |
| 5 standards | 12 | 0.6 | orthogonalised | 0.86 | R6N12 lipid/metab: **below 0.90, "not checked"**; the rate goes into the help |
| 50 oracle | 6 | 0.6 | orthogonalised | 0.69 | S3 (the ticket's hand figure was "near one half") |
| 50 oracle | 6 | 0.3 | orthogonalised | 0.00 | C5: the split's own correlation, exactly 0.3, is never among the largest 5 % |
| 50 oracle | 6 | 0 | orthogonalised | 0.00 | C0 and the other cells with the tie fixed at 0 (P8) |
| 40 + 10 changed | 6 | no factor | | 1.00 | C3 with the degraded list (A4: at least 80 %) |
| 40 + 10 changed | 6 | 0, with the factor | orthogonalised | 0.10 | C0 with the degraded list (reported, no mark) |
| 5 standards | 6 | 0.6 | orthogonalised | 0.28 | S3 lipid/metab (reported) |

At 3 per group rule L gives no level (10 distinct arrangements, below 20). The derivation uses normal errors on the log scale; for transcriptomics it stands for the log-CPM of 5,000 genes and is an approximation, stated as such. The lipid/metab figure takes the whole strength for the factor; with the strength shared with the drift it is lower still.

**(iii) The count rule and the shuffle count in null cells.** The rule (`sva::num.sv`, method "be", 200 row-wise shuffles) counts a pattern while at most 10 % of the shuffles reach its share: the count is at least 1 when the first pattern is reached by at most 20 of 200. If the observed share is exchangeable with its 200 shuffles the number reaching it is uniform on 0 to 200: **one or more patterns counted in 21 / 201 = 10.4 % of null runs; the largest pattern reached by at most 10 shuffles in 11 / 201 = 5.5 %** (A1's statistic, limit 7.5 %). The shuffle rearranges each feature's residuals and removes the group model again, which is not an exact rearrangement of the residual space; the departure from 5.5 % is what A1 measures. In C3 with the decoy layout removed the same figures hold (P6).

### S5.4 Predictions with their magnitudes (simulators)

- **P1.** A1 holds for every statistic of 5.4 in every script that checks it. C3 and S13: one or more patterns counted in about 10 % of runs (derived 10.4 %), the largest pattern reached by at most 10 shuffles in about 5.5 %. S14: D3 "not computable" in most runs of classic and lipid/metab (half missing leaves fewer than 20 features measured in every sample); computed in transcriptomics. Lipid/metab's D5 level on 5 standards is conservative (steps of 0.2): exceedance at or below 5 %.
- **P2.** As the ticket (no heavy-tail decoy is run; S7's rows are reported).
- **P3.** D3 counts one or more patterns in at least 95 % of C0's runs and in fewer than 80 % of T025's.
- **P4.** A3 for D3 holds (median absolute difference at most 0.05) in C3, T025, T05, T1, C0 for the noise term and in C0, C5, S3 for the overlap; S1 (3 per group) is reported and may exceed 0.05.
- **P4b.** At 6 or more per group the median product of D7 is within 0.05 of the arm's median moderated standard-error ratio for arms 7, 8, 31, 51, 52 (classic, limpa, lipid/metab). At 3 per group it is not required; the half-width ratio exceeds the moderated ratio by qt(0.975, nu1 + d0) / qt(0.975, nu0 + d0) (1.14 at 3 against 3 with one factor and no prior information).
- **P5.** D5 with the oracle controls: R6N12 at least 80 % (derived 1.00; limpa 0.96); S3 about 0.7 (derived 0.69); C5 below 5 % (derived 0.00); no level at 3 per group. D3's largest share does not see the tie: C5 against C0, area under the curve at most 0.65.
- **P6.** As the ticket for classic and limpa (S8 and BU with the batch removed: one or more patterns in at least 80 % of runs). Transcriptomics and lipid/metab: S8 holds no factor beside the batch (S5.3 i), so with the batch removed transcriptomics counts one or more patterns in about 10 % of runs; lipid/metab keeps its drift and is reported without a prediction. BU: D2's set median above its level in at least 80 %.
- **P7.** BN: D2 computed with the nested label, D1 lists the pairs from `inestimable_pairs`; BA: D2 "not computable"; both `aliased` for the batch options, on every run.
- **P8.** In C0, C4, S7, G4, G6 (classic, transcriptomics, lipid/metab) D5's exceedance with the oracle controls is below 2 % (derived 0.00), and D6's and D7's overlap of arm 7 exceed the random-factor reference in fewer than 2 % of runs. Not read for limpa.
- **A3 D1.** On the features measured in every sample arm 51's unscaled standard-error ratio to arm 1 (`unscaled_lo` and `unscaled_hi` both) equals D1's factor within 1e-8 in S8, BC and BM: 1.0607, 1.3416 and 1.0000 (classic and lipid/metab). **Limpa (decided, VAL-633 (2)): "not checked".** Its test fits with precision weights estimated under each model, so the unscaled ratio differs feature by feature and cannot equal a number of the layout at 1e-8; arm 51's unscaled ratio on the features measured in every sample is reported per cell (median and range; keys `unscaled_med`, `unscaled_lo`, `unscaled_hi`) and D1's cost sentence is labelled there as D7 is ("computed without the weights"). **Transcriptomics (decided, VAL-637 (2)): "not checked"** for the same kind of reason (the count model's test has no standard error of this form, so the column `se` is blank there): D1's factor is reported per cell, median and range over the runs, without a comparator.
- **A4.** D5 with the degraded list in C3: at least 80 % (derived 1.00); in C0: about 10 %, reported. D8 with the degraded list in C0: after below before (direction only).
- **Arm 65 (D7 for the batch options), description beside A3:** in S8, arm 51's median product is near D1's factor times the noise term of a batch that explains variance (below 1.06); no mark beyond A3 D7.

### E18 addendum (committed before the re-send `kit316-o-batch-resend1`): the one test of run 47511551001 that gave no result

Run 47511551001 was as predicted on both sides except T12: on both sides it stops with `could not find function "kit316RouteObject"`. The test stood above the helpers it calls (`kit316RouteObject`, `kit316RouteListed`), so it never reached its expectations after the 23rd: a defect of the test file's order, with no result (VAL-537: the cause is identified, the fix touches the test file's order alone, no expectation changes, the re-send is recorded). Correction: the test is moved, unchanged, below the two helpers. **Re-send: the panel file on the head alone.** Prediction: `ok`, 666 expectations (655 + the 11 of T12 not reached), none failed. The base side of T12 (a guard, predicted to pass on the base) is not requested again and stays unobserved; the fail-first evidence of every other new test is in run 47511551001. If T12 fails on the head on an expectation, that is a result and is reported, not corrected a second time. Projection: about 1.8 core-h, to about 141 of 170.

## CP. The correction pass after the implementation audit (AUDIT-KIT-316-impl-20261205; ledger VAL-637; one pass)

**Bounded item.** The audit's findings I-01 to I-14 under the coordinator's rulings in VAL-637, and nothing else. Outcome: D8 computes on the DIA-limpa route and is shown to compute through every route's own kernel (I-01, I-02); the freeze reads as the ticket does in three cells (I-04); the automatic shuffle's size limit is the size the measured timing completes inside the deadline, the run-order text is corrected, the order is pinned and "Compute" is driven in the application (I-05); the scorer and the counted shard plan are committed with a presence check and the instrument gate (I-03); the freeze is pinned by a pushed commit (I-10); the full pass with R CMD check runs on the final tree with base sides (I-06); the small findings are repaired and the rest recorded as limits (I-07 to I-09, I-11 to I-14). Files: `R/utils_workflow_dia_products.R` (the D8 kernel of `diaRuvDiagnosticsRunInputs`), `R/func_ruv_diagnostics.R` (one constant), `R/mod_omic_norm_ruv_diagnostics.R` (a dropped request, D1's label under limpa), the two KIT-316 test files, `test-kit261-norm-run-button.R`, the run copies, and this ticket's records. Exit: the stop point for a narrow re-check, before any counted request. No RUV or DA compute function is edited.

### CP-T. The timing grid for the automatic size limit (committed before the request `kit316-s-timing-grid-1`; simulator line)

**Why a grid and not the one number.** The measured timing of record (`pilot/k316-timing.tsv`) is one shape near the limit: 20,000 features by 100 samples, 400 s for one estimate and 782 s for the two-variant request. Scaled by the size alone (complete features times samples squared) that gives 195 s at 5e7. Read with the two other measured shapes (1,000 by 12 and 20,000 by 500) the time per decomposition is not proportional to the size: it fits c p + a p n + b p n^2 with c = 1.17e-5, a = 3.43e-7, b = 5.35e-9 seconds (p complete features, n samples; three points, three constants, so a description and not a test). The estimate shuffles every row in R, so a matrix of many features and few samples costs more per unit of size than the measured shape. The limit is therefore measured on several shapes before the constant is set.

**The run.** `sim/k316_timing.R <out> grid`: the two-variant shuffle request (a declared batch; `requested = TRUE`, so no size limit and no deadline; one core, reference BLAS) on fourteen shapes: sizes 1e7, 2e7, 3e7 and 5e7 at 24, 48 and 100 samples (features = size / samples squared), and 20,000 and 60,000 features at 12 samples. Seconds, megabytes and statuses only. The head is d814f6dc8's package with this script; the request does not read the constant.

**Predictions (seconds of the two-variant request, by the fitted description; each within 30 %).**

| samples | 1e7 | 2e7 | 3e7 | 5e7 |
|---|---|---|---|---|
| 24 | 161 | 321 | 482 | 803 |
| 48 | 71 | 141 | 212 | 353 |
| 100 | 40 | 80 | 120 | 200 |

At 12 samples: 133 s for 20,000 features (size 2.9e6) and 400 s for 60,000 (size 8.6e6). Every status `ok,ok,ok`.

**The rule that sets the constant, fixed now.** `RUV_DIAGNOSTICS_AUTO_SIZE` becomes the largest of 5e7, 3e7, 2e7 and 1e7 at which the request ends in at most 270 s (the 300 s deadline less a tenth for a slower machine) on all three shapes of that size. If none does, the constant is 1e7 times the smallest ratio of 270 to the measured seconds at 1e7, rounded down to one digit, and that is reported. The two shapes at 12 samples are below every candidate and are not part of the rule: they are reported, and a request that outlasts the deadline below the limit keeps the status `timed_out` (ticket 3.7), which is recorded as a limit with the shapes it was seen on. Predicted outcome: 1e7 (2e7 fails on 24 samples by about a fifth; 3e7 and 5e7 fail there by more).

**Projection.** About 60 minutes of requests and 10 of installation in one job: about 4.7 core-h, simulator line (66.63 recorded; ceiling 470 with the counted plan's 367.9 reserved, so 35.5 free before it).

### CP-A. The freeze amended as the ticket reads (I-04; VAL-637 (2); text only, before any counted request)

Three cells of S5.2 changed, and one paragraph of S5.4; nothing else of S5 moved.
- **Transcriptomics, A1 for D6 of arm 7: judged.** The row "A1 D6, D7 overlap of arm 7" is now two rows; only D7's A1 stays "computed, not judged" there (ticket 5.4 exempts D7 alone).
- **Lipid/metab, the order of D5 along C0, C5, S3: checked.** It can be computed: the cell medians of the share on the 5 standards exist with their exact 95 % intervals. The share moves in steps of 0.2, so two cells can have the same median; equal medians are not a reversal (the ticket's rule fails an order only on a reversal with intervals apart). No departure is recorded.
- **Transcriptomics, A3 for D1: "not checked"**, as limpa (VAL-633 (2)), for the same kind of reason (edgeR's test has no standard error of this form). D1's factor is reported per cell, median and range over the runs. For limpa the reported numbers are arm 51's unscaled ratio on the features measured in every sample, median and range (the run copies now write the median beside the two ends, `unscaled_med`).
- S5.4's "[open]" on limpa's A3 D1 is replaced by the two decisions.

### CP-S. The scorer, its instrument gate and the counted shard plan (I-03; VAL-637 (4); committed before the lifecycles they are tried on)

- **Scorer:** `sim/k316_score.py` (Python, no R; run locally on downloaded rows). Its header states how each mark of 5.4 is read from the rows. Readings that the ticket's text leaves to the scorer, fixed here before any counted row exists:
  1. *A1 for D7's overlap on the features measured in every sample.* The rows hold no such leaf of D7. On those features the overlap is the overlap of the factors on all samples, which for two groups is 1 / sqrt(1 - joint^2) with D6's joint correlation (exact; CR has two groups), read against D7's own reference. In classic and lipid/metab the same number is arm 7's unscaled ratio on those features, and the largest difference between the two is printed. D7's reference uses the draws of D6's, so in a two-group cell A1 for D6 and for D7's overlap are one event; both lines are printed.
  2. *A2 for D7 among arm 7's runs in C0 and C1 ("at most 10 %").* Read per cell, both must hold; the pooled rate is printed.
  3. *A3 for D7 in a cell of more than two groups (C7).* The rows do not hold the test's order of comparisons, so the comparisons are paired by sorted value there; the mark is read with and without such cells and is "not decided" if the two readings differ.
  4. *A3 for D8 in S3 and R6N12 ("below by at least half of the excess over 5 %, median run").* Per run (before - after) - (before - 0.05) / 2; the median over runs is at least 0.
  5. *Limpa has no gate:* its test is the weighted fit, so the identity below does not hold there by construction.
- **Instrument gate (T7's identity), read before any mark.** Classic and lipid/metab (the test is the plain limma fit): in every run of two groups with arms 7 and 62 `ok`, D7 `ok` and the same number of features under both medians (`n` of arm 7's `se`, `features` of D7's pair), arm 7's median ratio to arm 1 of the unmoderated standard errors equals arm 62's median product of D7 within 1e-8 (relative). The run copy judges the same blind and writes `t7.gate.status` (`pass`, `fail`, `sets_differ`) into arm 62's statuses, so a lifecycle shows it before any counted send. The gate fails on any `fail`, or when a gated script holds no run in which it could be read; then no mark is printed. A failed gate is an instrument defect (VAL-54), not a result. Where the two counts differ the identity is not exact and is not read (`sets_differ`, counted and printed).
- **The A3 `se` comparator, inspected (code read; no result).** `k316FitSe` reads the test's own fit: `stdev.unscaled` times `sigma` (unmoderated), times the square root of `s2.post` (moderated), and the half-width with `df.total`; `k316SeRatios` takes, per comparison, the median over the features with a finite ratio of the arm's value to arm 1's, matched by feature id. Two limits found: the comparisons are keyed by their position (`c1`, `c2`, ...), not by name (reading 3 above); and under limpa the fit is the weighted one, so the ratio is the test's own and D7 ("computed without the weights") is compared with it as the ticket says, labelled.
- **Counted shard plan:** `pilot/counted-plan.tsv`, written by `sim/k316_counted_plan.py` from the pilot's and the lifecycles' seconds (no result read): 42 jobs, 382.1 core-h with set-up (transcriptomics 20 jobs 203.5, classic 7 jobs 49.5, lipid/metab 9 jobs 76.8, limpa 6 jobs 52.3). Every job is one request of one invocation on four cores, cells of one run count and one seed block, the count passed twice (CR's count in classic and limpa follows from that), the first run as the sixth argument and as `K124_FIRST_RUN`; a job holds at most 12 core-h of projected work inside the four-hour limit of 16. This is 14.2 core-h above the second projection (367.9, 23 jobs filled to the limit): the price of 19 more set-ups for room against a slower runner. First send: job `c-s3-01` alone (VAL-637 (5)).

### CP-F. The fail-first pair of the correction pass (committed before the request; engineering line)

Head against a base that is the head's tree with the three package files of this pass as they were at 41bb0b748 (`R/utils_workflow_dia_products.R`, `R/func_ruv_diagnostics.R`, `R/mod_omic_norm_ruv_diagnostics.R`; branch `kit-316-base-file`). Files: `test-kit316-ruv-diagnostics.R`, `test-kit316-ruv-diagnostics-panel.R`, `test-kit261-norm-run-button.R`.

**Head:** the three files pass, no failure, no error.

**Base, failing tests, each for its stated reason and no other:**
- Panel, "I-01 DIA with limpa after a supplied-list run": the cause is shown on both sides (`computeRuvCovariates` on a row subset of the table stops with a message about row names; this expectation passes on the base too); the kernel on the whole list does not return a matrix; D8's status is `not_computable` and the failure message carries `estimate_refused` and the row-names text. Whether the count-estimate counter is above 0 on the base depends on which of the two fails first there; it is reported as found.
- Panel, T14 (D1's sentences with the batch options): the label of the unweighted route after the cost sentence is missing.
- Panel, the F-01 test: the stub runner receives no `dropped` callback (length 0, expected 2).
- Statistics, T16: the constant is 2e8, and the 30 by 1,300 fixture (5.07e7) is computed where the head returns `not_computed_size`.

**Base, passing (tests that are new evidence of behaviour the base already had):** the two I-02 route tests (classic proteomics and transcriptomics after a supplied-controls run: D8 `ok` through the run's own kernel, 60 usable controls, k 1, halves 30 and 30, no count estimate repeated) and the whole of `test-kit261-norm-run-button.R` (the order pin in G2 and G3, and the Compute test: entry gives the size status, Compute disables Run and a press is refused, a failure at the worker is logged and leaves the statuses, a second Compute computes). If one of these fails on the base, the line is reported; it is then a behaviour this pass changed.

Projection: about 5.5 core-h (the E18 pair: 2.47 and 2.42).

### CP-L. The four lifecycles on the head of the correction pass, and the presence check (committed before the requests; simulator line)

- Every check of the four lifecycles passes. New checks: five per script for D8 (C0, CR, T025, R6N12, H65: the supplied list's D8 has the script's status on at least one `ok` row and `not_computable` on none) and two for the gate in classic and lipid/metab.
- **Limpa: D8 is `ok` on all five cells, oracle and degraded list, in every `ok` row** (it was `not_computable` in 25 of 25). Classic and transcriptomics `ok` as before; lipid/metab `outside_validated_size` (5 standards).
- **Gate:** read on every run with arms 7 and 62 `ok` and D7 `ok`, no `fail`. Predicted `pass` on every such run (both medians run over the features with a residual degree of freedom in both fits). `sets_differ` on some runs of a cell with missing values would mean the test and D7 count the tested features differently; it is reported with the cells, and the gate then rests on the runs where the counts agree.
- The redaction holds: `dg` and `se` hold keys alone.
- **Presence (`k316_score.py presence` on the downloaded rows):** for every "yes" cell of S5.2 the leaves the scorer reads exist and the diagnostic is `ok` in at least one lifecycle run, on the mark's own cell or on the lifecycle cell that stands for it (C3 and S13: CR; C1 and C5: C0; S3: R6N12; T05 and T1: T025; the other declared cells: S8). A leaf found absent because the scorer names it wrongly is corrected in the scorer and the check repeated locally: no run is needed for that, and it is reported. A leaf the rows do not hold is an instrument defect, reported.
- Projection: about 6.1 core-h for the four (0.80, 1.62, 2.28, 1.36 at the last send, plus D8 on limpa).

### CP-P. The full pass with R CMD check on the final tree, with base sides (I-06; committed before the requests; engineering line; sent after CP-F and CP-L have been read)

Final tree: the correction pass on origin/v0.9-staging 487b06736 (merged into kit-316 by a normal merge; KIT-302's import and its record section came with it). Base: 487b06736 alone.

- **Head, 126 files in 5 shards** (the 125 of run 47492537778 and `test-kit302-psm-import.R`): the two KIT-316 files, `test-kit261-norm-run-button.R` and `test-kit302-psm-import.R` are `ok`. Not `ok`: the 22 files that were not `ok` in run 47492537778 other than `test-kit261-norm-run-button.R` (corrected since, E15), and no other. No time-out, no crash.
- **Base side of every file not `ok` on the head:** the same failing tests, apart from differences of the four classes this ticket has named since E9 (lists of registered operations and publications; UI digests and registered outputs; request, call and notice lists; counts of store entries). No state, table, existing figure, statistic or output hash differs between the sides.
- **`test-prot-norm-core.R`:** its failures are the same on base and head, the 50 record and provenance digests that moved against the earlier base among them: they came with KIT-313 and KIT-314, which the base now holds. **If they differ between the sides, the pass stops there and it is reported** (the coordinator's instruction).
- **R CMD check, head against base:** the same status and the same notes on both sides; nothing new on the head.
- **`test-kit247-design-resave.R` alone, 90-minute limit:** `ok`.
- Projection: full pass about 35.5 core-h, the check pair 1.8, the base side about 9.4 (22 files, 7,400 s at the earlier head), the resave file 5.4: about 52; with CP-F 57.6, against 69.82 free on the engineering line (140.18 of 210).

### CP-G. The instrument gate judged per feature (the one correction of the gate; committed before the re-sends `kit316-s-lc-s1-7` and `kit316-s-lc-s4-7`; simulator line)

**Bounded item.** The gate of CP-S did not hold in its lifecycles (runs 47534651130 and 47534659099): classic `fail` in every run, lipid/metab `sets_differ` in every run. This is a defect of the gate as built, with no result read. Files: `sim/k316_common.R` (`k316SeRatios`, `k316T7Gate`, `k316OverrideComplete`), `sim/k316_s1.R`, `sim/k316_s4.R`, `sim/k316_lifecycle.R`, `sim/k316_score.py`. Checks: the two lifecycles again. Exit: the predictions below hold, or the pass stops here and it is reported (one correction of this item).

- **Cause, read in the code.** The classic script's test (`da`, the package's `runTestsContrasts`) takes its comparisons by `limma::contrasts.fit`. With the factors in the model that step is approximate for a feature with a missing value; D7 takes them by `ruvExactContrastsFit` (decision M29), as the shipped in-model test does. The two medians therefore differ in classic wherever values are missing, and the identity T7 does not hold between them. In lipid/metab arm 7 runs the package's own test, which is exact; there the gate was never read because arm 7's `n` is not D7's `features`.
- **The gate now.** Per feature, on the features measured in every sample (every contrast step is exact there): arm 7's ratio to arm 1 of the unmoderated standard errors against D7's product of the same factors, matched by feature id, within 1e-8 (relative). `k316SeRatios` keeps arm 7's per-feature ratios of the run (runs of one comparison); arm 62 refits D7's two fits on those features (`ruvDiagD7Fits`) and writes `t7.gate.status`: `pass`, `fail`, or `none_complete` (no such feature). The scorer reads that status and no longer recomputes from medians: the gate fails on any `fail`, or when a gated script has no `pass`. Under `K316_LIFECYCLE` every feature is refitted and three statuses report the number compared, the largest relative difference among them and the largest over all features both sides tested. The tolerance and the scripts with a gate are those of CP-S. This paragraph replaces the gate paragraph of CP-S and the gate line of CP-L.
- **Predictions (both lifecycles; every other check as in runs 47534651130 and 47534659099).**
  - Classic: all 96 checks pass. `pass` in every run with arms 7 and 62 `ok` and D7 `ok` in C0, CR, T025, R6N12, S8 and H65; at least one feature compared in every such run; the largest difference on those features below 1e-8 (expected near 1e-12). Over all features the largest difference is above 1e-8: that number is the size of the approximation of the harness's test, per feature. Its size is not predicted; it is reported.
  - Lipid/metab: all 96 checks pass. `pass` in every such run; the largest difference below 1e-8 on the features measured in every sample and also over all features (the package's test is exact).
  - A `fail` on the features measured in every sample would be a real difference between D7 and a test's standard errors: reported, no further correction.
- **What this opens (for the coordinator; no change is made here).** Ticket 5.4 A3 compares D7's product with "the realised ratio" of the reference arm's standard errors (the column `se`). In classic that reference is the harness's test with the approximate step, not the shipped in-model test with the exact one. The scorer reads A3 D7 as the ticket and the freeze have it; the size of the difference is the number above.
- Projection: 0.91 and 1.02 core-h at the last send, about 2.0 with the refit. Simulator line after it: about 80.0 spent, the counted plan 382.1, ceiling 470.

**CP-G addendum (committed before the re-sends `kit316-s-lc-s1-8` and `kit316-s-lc-s4-8`; VAL-54 and VAL-537, re-send 1 of 3 of each).** Runs 47537841120 and 47537843692 gave no check table: the check script stopped with "object 'sizes' not found" after the complete stage (the line that creates the list was placed after the loop that fills it; a slip of the CP-G edit of `sim/k316_lifecycle.R`). Nothing judged is changed: the one line is moved before the loop, and the run copies, the gate and the scorer are as sent. The complete stage's rows of the two runs had been written and were read before this re-send: the gate is `pass` in 30 of 30 runs of each script. The predictions of CP-G stand for the re-sends, all 96 checks of each script included. Projection: about 2.1 core-h.

### CP-H. Addendum on the A3 D7 comparators (coordinator's ruling of 2026-12-06 after `CHECK-classic-sim-contrasts-20261206`; committed while the first counted job runs and before any mark is opened; the freeze does not change)

No cell, run, mark, tolerance, reading or scorer line changes. This addendum states on what the A3 D7 comparisons rest and how a miss is attributed.

- **The fact.** The column `se` of a reference arm is read from that arm's own fit. Where the fit has a covariate beside the groups and takes its comparisons by `limma::contrasts.fit`, the standard error is approximate for a feature with a missing value (classic, lipid/metab) or with per-observation weights (DIA-limpa). D7's product is exact (`ruvExactContrastsFit`).

| script | reference arms of A3 D7 whose `se` is approximate | exact |
|---|---|---|
| classic | 7, 8, 31 (the harness's `da`; VAL-646 (4)) | 52 |
| DIA-limpa | 7, 8, 31 (the harness's `routeTest`, `R/func_prot_limpa_da_helpers.R:32`; under the weights) | 52 |
| lipid/metab | 8, 31 (the harness's `daKernel` through `testWithW`; `applyLipidDaContrasts` with its default step) | 7, 52 (the package route) |
| transcriptomics | no `se` column; A3 D7 is a description there | |

  Arm 51 (the batch alone in the model) also takes its comparisons by `limma::contrasts.fit` in classic, DIA-limpa and lipid/metab; there that is the step the package ships for that option. It is recorded here as a fact of the same kind; the ruling names the arms above.
- **What the gate covers.** CP-G judges arm 7 only. In classic it shows agreement on the features measured in every sample. In lipid/metab arm 7 is exact, so the gate's agreement over all features says nothing about arms 8 and 31. DIA-limpa has no gate.
- **Attribution of a miss (the ruling).** A miss of A3 D7 for lipid/metab arms 8 and 31, or for DIA-limpa arms 7, 8 and 31, is attributed first to the features with missing values (lipid/metab) or to the weights (DIA-limpa), as in classic. In DIA-limpa D7 is also "computed without the weights" (labelled since S5.2), so two differences are mixed in that mark. The verdict the scorer prints is not changed by the attribution; the attribution is written beside it.
- **What is not known.** A3's tolerance is 0.05 on a median ratio. The lifecycles wrote no median for these arms, and the run copies write no ratio on the features measured in every sample alone for the moderated standard error, so the size of the approximation in these marks is not known before the marks are read. From committed records of another ticket (KIT-124's exactness round, arm 25 against arm 7) the approximation is small in classic and DIA-limpa and largest in lipid/metab.
- **The pin.** This addendum is appended; the text above it is byte for byte the pinned file (sha256 3a04f0b5...4cc663 at 5b059bc47). Counted requests keep naming package commit 5b059bc47; the run copies, the scorer and the plan are unchanged.
