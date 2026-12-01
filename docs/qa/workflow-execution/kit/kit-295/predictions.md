# KIT-295 shared stage: predictions, written before each request (VAL-54). Amended in their own commit before a re-send.

## Request A (parse check, S0, F-R) at package commit 8f051cac

- parse-check: all 7 prepare.R, 7 test-prepare.R and the 5 R files of this folder parse (exit 0). A parse error is a mechanics defect: fix, amend this file, re-send (at most 3 per item).
- S0: every https URL of the seven inputs.tsv answers with HTTP 200 after redirects (HEAD, or a one-byte range GET where HEAD is refused) and the served size equals the declared bytes wherever the server reports a length. The Bioconductor current URLs answer 200; the archive URLs of airway 1.32.0 and seqc 1.46.0 answer 200 or 404 (an unpredicted 404 on the current URL is a stop). Rows with a members file keep the zip size.
- F-R: PRIDE answers `Accept-Ranges: bytes`, the ranged end-of-central-directory read returns 206, the zip is not ZIP64, and all four IonStar members verify by SHA-256 (gate F-R passed). If it does not, the fallback is the per-job resumed full download in a job with enough disk and the owner is told.
- Spend: one job, about 6 minutes (set-up 4 to 5, scripts 1 to 2), about 0.4 core-hours.

## Requests P1 to P3 (step P: the seven preparation jobs, `prep-run.R`), written before the requests

Request A's outcome: parse check passed, gate F-R passed, S0 had one unpredicted row (KIT-163 counts at NGDC: curl exit 35 on the HEAD; the harness download retries with resume). Spend of A: 13.5 job minutes, 0.90 core-hours (set-up 11.5 minutes; every later estimate uses 12 minutes of set-up per job).

Requests: P1 = KIT-160 alone; P2 = KIT-162 then KIT-163; P3 = KIT-161, KIT-165, KIT-166, KIT-168. All fetch by accession with resume and the MANIFEST SHA-256 check; nothing goes to the laptop.

Predictions (the preparations and their tests were written without running R, so the first run of each is also its first test):
- Fetch: every role verifies (size then SHA-256); the NGDC `counts` file needs at least one resumed attempt. KIT-161: Cox zip whole (38 MB), IonStar by range (4 members, as F-R).
- Ticket tests: the bulk pass; I expect one or more test failures or errors per preparation from blind writing (a mechanics defect: fixed, committed alone with this file amended, re-sent; at most three per item). A test that skips for a missing package is recorded as skipped.
- `prepareInputs`: completes for 160 (p15), 161, 162, 163, 165, 166, 168. An unpredicted refusal that names a data fact (a column, a count) is a stop for that item, not a fix: for example KIT-162 gate F0 (the Proteome Discoverer protein export exists), KIT-165 G-L2's expected counts, KIT-166 G-M1.
- Counts recorded: PXD055981 protein groups at most 8,335; Cox 6,694; IonStar `ion1` and TMT protein groups under 10,000; ST002402 block rows positive 342 and negative 212; Quartet RNA rows five-digit; ERCC row counts recorded for Quartet, SEQC and Schurch (no prediction of their value: it decides the supplied-control rows).
- Time and spend: P1 about 40 minutes of scripts (1.2 GB report, parquet read) plus 12 set-up = 52 minutes, 3.5 core-hours; P2 about 30 plus 12 = 42, 2.8; P3 about 25 plus 12 = 37, 2.5. Total about 8.8 core-hours, attribution "step P, preparations and their tests, for KIT-1NN".

## Amendment after P1 to P3 (before requests P1b and Q): spend and verdicts

Spend of P1 to P3 was 4.94 core-hours (1.92, 1.68, 1.34), against 8.8 predicted. Outcomes: KIT-161, 163, 166 and 168 passed their tests and completed `prepareInputs`; KIT-165 completed it with 2 failed and 2 errored of 29 tests; KIT-162 completed it with 7 of 14 tests erroring; KIT-160 (P1) stopped at fetch: the DIA-NN report's SHA-256 differed after a resumed download (instrument defect, VAL-54 item KIT-160, defect 1 of 3).

Fix 1 (commit alone, before this request): `k295Download` hashes each file against the manifest as it is received, and a resumed file that does not match is deleted and fetched again from zero; every attempt is logged (`p-160-download.log`). `prep-run.R` writes the failure messages of the ticket tests (`p-NNN-test-failures.txt`; fixtures are synthetic, so the messages hold no data).

Request P1b (KIT-160 only, same script): predictions: the fetch verifies; if the SHA-256 still differs after a fresh non-resumed download, the deposited file differs from MANIFEST and that is a stop for the owner (not a fix). The ticket tests give 1 error as at P1 (its message is not yet known). Spend about 29 minutes, 1.9 core-hours.

Request Q (tests only, `prep-run.R <n> <out> tests`, KIT-162 and KIT-165): predictions: the failures are defects of the blind-written tests or code (a diagnostic run: no fix is claimed by it). Spend about 16 minutes, 1.1 core-hours. The fixes follow in their own commits, each with this file amended first, and are re-sent with one more request.

## Lifecycle requests L-prot, L-trx, L-metab, L-lipid (`lifecycle.R`), written before the requests

Sets (the smallest of each family, 7.1 L): proteomics `cox-full` (KIT-161, route `prot_lfq`, 6 samples; the DIA, limpa and TMT routes are not in the lifecycle); transcriptomics `airway-full` (KIT-168, `trx_screen`, 8 samples); metabolomics `Z168` (KIT-166 design A, `metab_lc`); lipidomics `lipid_s0-u921` (KIT-165, the lifecycle's own index, `lipid_canonical`, an allocation of 12 extracts, KIT-299 3.1). Options per job: legacy Automatic, legacy Manual, groups_all_features, first_pass_nulls, none, plus supplied_controls where the preparation yields a control list (proteomics, lipidomics, metabolomics; not transcriptomics: airway has no declared controls); `technical_replicates` is not applicable on these sets. One induced failure per job (a contrast naming the absent group `ZZ`), and in the lipidomics job one induced refusal (the first assay cut to 15 features: fewer than the 20 complete features the factor count needs, reason class `ruv_factor_count_too_few_features` under `omics_ruv_factors_refused`; the cut table is a private copy, no declared value changes).

Blind outputs, enumerated in advance: per option the outcome class (`completed`, `refused` with class, `failed` with class); k, rule, controls (from `ruv.tsv`); that `da.tsv` exists with the declared columns including the raw p-value, or the refusal class is recorded; the route's fold-change threshold from the input ledger; the pre-RUV state fingerprint and the SHA-256 of `matrix_pre_ruv.tsv`; the samples retained; seconds and peak memory per journey. The numbers of the matrices and tables are not read.

Predictions:
1. Every cell ends in exactly one of completed, refused (classed) or failed (classed); no cell is lost (`not_started`, `did_not_complete` without a class is an instrument defect).
2. `none` completes on every set. The induced failure ends `failed` (the absent group stops the contrast step); the lipidomics induced refusal ends with the warning class `omics_ruv_factors_refused` on the cut assay, the journey completing on the other assay.
3. Within each set, every completed option shows the same pre-RUV state fingerprint and the same `matrix_pre_ruv.tsv` SHA-256 (the hash-identity check). A mismatch is an instrument defect (fix, at most three per set), not a result.
4. On Cox (3 against 3) at least one option is refused or fails with a classed reason (the factor count or k limit); on airway (4 against 4) likewise possible; this is not asserted for a particular option.
5. The route's fold-change threshold appears in the input ledger for every completed cell (RC2-11); `da.tsv` has the raw p-value column.
6. Measured, not predicted: A per journey and f. Planning values: A about 8 minutes (Cox), 5 (airway), 2 (metabolomics), 2 (lipidomics); f 2.19 (kit-159).
7. Spend: about 3.3, 2.3, 2.0 and 1.7 core-hours (including 12 minutes of set-up each), 9.3 in all.
8. Failure modes expected from untested code (instrument, VAL-54): `valRunCells` environment, the ledger read, the fingerprint extraction; each shows in `cells.tsv` or the console and is fixed under VAL-54.

## Amendment after request Q (run 46624075628), before the fixes and request Q2

Q's diagnostic verdicts (as predicted: defects of the blind-written code or tests, not data facts):
- KIT-162, 7 errors, one cause: `plexTable` drops the `Accession` column when a plex has no rows (`rownames` of a zero-row matrix is NULL), so the names vector was one too long. Code defect, fix 1 of 3 for the KIT-162 item: `Accession` is taken as `character(0)` in that case.
- KIT-165, 2 failures and 2 errors: (a) two expectations compare a named value with an unnamed one (test defect; fix 1 of 3: `unname`); (b) the synthetic deposit tables of the two polarities share their `m/z_RT` keys, so the ticket's own `k165_key_duplicate` refusal fires on the fixture (test defect, in the same fix commit: the fixture's keys are distinct per polarity; the preparation's refusal is the ticket's and stays).

Request Q2 (tests only, KIT-162 and KIT-165, then KIT-160 with P1b's result in hand): predictions: KIT-162 14 of 14 pass and KIT-165 29 of 29 pass. Another failure is a further defect of the same item (fix 2 of 3). Spend about 16 minutes, 1.1 core-hours.

## Amendment after the first lifecycle requests (runs 46624363330, 46624369081, 46624374809, 46624379834), before the re-sends

Verdicts against the lifecycle predictions:
- Transcriptomics (airway-full): predictions 1, 2 (none completes; the induced failure fails) and 3 held: all five options and the baseline completed, the pre-RUV state and `matrix_pre_ruv.tsv` identical across the 6 completed cells, the induced failure `did_not_complete`. A alone 46.6 s, wave 1 of 6 cells in 178 s, f estimate 1.57, peak 2.07 GiB. The planning A (5 min) was high. No re-send needed for this set.
- Proteomics (cox-full): all five options and `none` completed (6 of 6), identity held, the induced failure `did_not_complete`; A alone 183 s, wave 1 of 6 cells in 702 s, f estimate 1.57, peak 2.52 GiB. Prediction 4 (at least one classed refusal on 3 against 3) did NOT hold: nothing was refused; recorded, not absorbed. Instrument defect (fix 1 of 3 for the proteomics lifecycle): the supplied-controls wave did not run because `paste()` of a NULL appended an empty tail to the run names, so the pre-RUV matrix was not found; `runname()` now builds the names once. The check of the induced failure had the same name defect.
- Metabolomics (Z168): every cell ended `did_not_complete` (error) after about 50 s, no record written; and lipidomics (lipid_s0-u921): every cell ended `did_not_complete` after 2 to 8 s. Both unpredicted (prediction 1 and 2). Cause unknown: the cell runner kept only the message hash. Instrument fix 1 of 3 (metabolomics, lipidomics): `runCell` now writes the error class, the first 400 characters of the message and the first 25 calls to `error.txt` beside the record (the message is the app's; identifiers in it are the preparation's synthetic-free structure, kept to 400 characters).
Re-sends (one per set): proteomics `only=supplied` (the baseline and the supplied-controls arm, as wave 2 of the first request: prediction: supplied_controls ends completed or refused with a class, and its pre-RUV state equals the first request's); metabolomics and lipidomics in full. Predictions for the two re-sends: the error found is a defect in this code's use of the preparation's unit (a column, a path or an argument), not a data fact; the lipidomics induced refusal and failure then behave as predicted (2). Spend: about 0.9, 2.0 and 1.5 core-hours.
Spend of the first four lifecycle requests: see runs.tsv.

## Amendment after lifecycle re-send L-lipid-2 (run 46630036573), before the second re-sends of lipidomics and metabolomics

`error.txt` of the lipidomics cells: "argument is of length zero", raised directly in the cell runner. Cause (found by reading, confirmed against the metabolomics shape): a cell that does not complete writes no tables, so `nrow(tinfo)` was NULL and the record's own bookkeeping stopped the cell before the record was written, hiding the app's actual outcome (a refusal or an error of the route). So the 2 to 8 s endings of the lipidomics cells and the metabolomics endings after about 50 s are not yet outcomes. Fix 2 of 3 for both items: empty-table-safe bookkeeping in `k295-cell.R` and in the summary of `lifecycle.R` (the summary also stopped the job at its end on an empty record set).

Prediction for the next sends (metabolomics `Z168` and lipidomics `lipid_s0-u921`, full): every cell now writes its record; `none` completes on both sets (the route is the app's own); a cell that does not complete shows the class of its step; the induced failure fails; the lipidomics induced refusal shows `omics_ruv_factors_refused` as a warning class. If `none` itself does not complete on a set, that outcome is recorded and is the result of this look at that set (a quirk, not a defect), unless it is again a mechanics failure with no outcome.

## Amendment after L-lipid-3 and L-metab-3 (runs 46632455688, 46632460985), before the third sends (final allowed fix of each item, VAL-54)

Metabolomics Z168 (real outcome, now visible): every option including `none` is `refused` at the step `qc_itsd` (diagnostic) and then at `norm`, class `unclassed`, after about 43 s; the induced failure refuses at `design` (absent group). The Quartet metabolomics import declares no internal standard (KIT-166 F15; `import-is_pattern` is the empty box), and the default normalisation applies ITSD normalisation. KIT-166's own text (G-M6) fixes the contingency in advance: "ITSD refusing with no match: ITSD normalisation off forced for every arm, declared in the counted declaration". The cell runner therefore forces `norm-apply_itsd = FALSE` for the route `metab_lc` (reason recorded in the ledger). This applies the frozen text; it is not a tuning. Item fix 3 of 3 for the metabolomics lifecycle. Prediction: `none` and every option now complete or are refused with a class at their RUV step; the pre-RUV state and matrix are identical across completed options; if `norm` still refuses at `none`, STOP (a route fact, to the owner).

Lipidomics lipid_s0-u921 (real outcome, now visible): every cell, including `none`, ends `did_not_complete` with reason `unexpected_state` at `import`, after 2 to 8 s (the state after the import is not the expected head). The cause cannot be read: the cell runner keeps only the message hash for steps because the data are not redistributable (`record_messages = FALSE`). Fix 3 of 3 for the lipidomics lifecycle (diagnostic only): for this job the masked step messages are kept in the record (`K295_MESSAGES=1`); the messages come from the app on the preparation's structure (column names, counts) and the job output is the project's own aggregate; nothing else changes. Prediction: the message names an input or setting of the custom lipid import (a column mapping or an assay name in `unit$import_values`) that the preparation set differently from the app's custom import; this is then a defect of the preparation's `workflowCall`, to fix in the KIT-165 item. If the import message names a data fact, STOP.
