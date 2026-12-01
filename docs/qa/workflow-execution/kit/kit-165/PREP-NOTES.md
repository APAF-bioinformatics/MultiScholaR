# KIT-165 preparation notes (for the KIT-295 ticket-side runner)

Nothing here was run: there is no R on the writing machine. `prepare.R`, `tests/test-prepare.R` and `inputs.tsv` were written blind against the harness at `docs/qa/workflow-execution/kit/kit-159/harness`, and the first job that sources them is also their first test (ticket tests, failing first, on a runner). The only look at the data was at file structure (header lines, sheet names and dimensions, names of rows, counts); no area was displayed or recorded (`prelook.md` (a)).

## Files

| File | What it is |
|---|---|
| `inputs.tsv` | The five inputs of ticket 4.1 whose hashes `data/benchmark/public/MANIFEST.tsv` holds (the two deposit tables `not_permitted`, Supplementary Data 6 and 7 and the Supplementary Information `permitted`), generated from that manifest (URL, bytes, SHA-256, retrieval date). All `commit = FALSE`, all `optional = FALSE`. `bowden_table` and `ghorasaini_si` are not listed (hash recorded at G-L3; Ghorasaini's table is not retrieved). |
| `prepare.R` | `prepareInputs`, `buildTruth`, `featureKey` (the harness contract); `k165ReadBlock`, `k165MatchNames`, `k165Standards`, `k165Allocate`, `k165PlantScale`, `k165Plant` (ticket 7.1 names); `workflowCall`, `suppliedControls`, `compareCounts` (for the runner). |
| `tests/test-prepare.R` | testthat file, synthetic fixtures only: T165-1 to T165-5 and the preparation's refusals and outputs. T165-6 to T165-13 belong to `score-k165.R`, the coverage regimes and the hook. |
| `frozen-rules.md`, `build_frozen_rules.py`, `prelook.md` | The freeze record (KIT-295 7.0). 40 items in "Choices still open at the freeze". |

R packages used (all in `packaging/multischolar.lock.json`): readxl, janitor, cli, checkmate, withr; tests also writexl, testthat, and msrval (skipped when absent). No arrow, dplyr or data.table: the inputs are small.

## How the runner calls it

1. `source` it into an isolated environment (`msrval::valTicketEnv("prepare.R")` does it; it skips `tests/`).
2. `prep <- env$prepareInputs(data_dir, work_dir)` builds all 45 units (`lipid_s0` to `lipid_s3`, ten each; `lipid_full`, five splits). The runner may pass `datasets`, `unit_indices` (a named list: for example the lifecycle's own indices 921 and 922) and `areas_source` (`"auto"` default, `"sd7"`, `"deposit"`). The harness calls it with two arguments.
3. `prep$units` is a named list. Unit ids: `lipid_s<s>-u<i>` (i to three digits, for example `lipid_s1-u004`) and `lipid_full-sp<j>`. Each entry carries `dataset` (the set id), `unit`, `unit_role` (`draw` for allocations, `dependent` for splits; ticket 4.6), `seed`, `level` (s, NA for splits), `phi`, `index`, `files` (`assay1` = negative, `assay2` = positive), `design` (`sample`, `group`) and `design_full` (adds `extract`, `plate`, `well` (missing), `order_within_plate`, `material`), `design_path`, `contrasts` (`B-A`), `contrast_pairs` (`list(c("B", "A"))`), `import_tool = "custom"`, `import_values`, `assays` (`LCMS_Neg`, `LCMS_Pos`).
4. For `msrval::valRunWorkflow` use `env$workflowCall(unit)` (route `lipid_canonical`). It returns `script_args` (for `valActionScript`), `files`, `design` and `forced_inputs` (empty). The runner supplies the arm, the cell seed (KIT-295 10: the cited ticket's seed where one is cited; each unit entry carries its ticket seed as `seed`, which of a set's seeds the runner uses for the set's cells is the runner's declared choice), the normalisation variant (N1 or N2), `technical_replicates = FALSE`, and for `supplied_controls` the list of the next point.
5. Supplied controls (KIT-295 4.6, KIT-299 3.1): `env$suppliedControls(feature_ids)` takes the row names of the pre-RUV state (both assays, wave 1 `matrix_pre_ruv.tsv`) and returns `table` (one row per `LBL_` feature of the preparation, 10 negative and 11 positive, with `state_id`, `found`, `reason`), `controls` (the identifiers to supply), `n_expected`, `n_matched`, `share_matched`. A control the state lacks (for example removed by the intensity filter) is named, never dropped silently. It needs `prepareInputs` or `buildTruth` to have run in the same process. `ruv-controls.txt` in `work_dir` lists the preparation's own `LBL_` feature ids.
6. Truth and keys: `buildTruth(data_dir)` returns `list(null = ...)`: key `<assay>:<feature_id>`, class `endogenous`, `unannotated` or `standard`, `expected` 0 (missing for standards, `excluded`, reason `standard`). `featureKey(feature_id, arm)` maps a feature id to that key through the preparation's table (exact id, then after `janitor::make_clean_names`; else `unmapped`); it reads process state. The key universe is every prepared feature (`prep$features`).
7. Counts: `prepareInputs` prints nothing; the counts are in `prepare-counts.tsv` (and the returned `counts`), columns `item`, `assay`, `value`. `env$compareCounts(counts)` compares them with the ticket's.

## Files written (under `work_dir`; feature-level, stay in the job: the deposit is not redistributable)

`prepare-counts.tsv`; `colmap.tsv` (extract, sample, plate, the supplement's and the deposit's column for each extract and polarity); `ruv-controls.txt`; `unit-table.tsv` (unit, set, level, phi, index, seed, role); per unit under `units/<unit>/`: `lipid_neg.tsv`, `lipid_pos.tsv` (`feature_id`, `annotation`, the unit's `S_R<nn>` columns, values as read, empty = missing, zeros left as 0), `design.tsv`, `contrasts.tsv`. Nothing feature-level may be committed.

## Counts the preparation records, and what the runner confirms

KIT-295 9.2 item 5 asserts the plates 2 and 3 block has 342 rows in positive against 212 in negative: `prepare-counts.tsv` item `block_rows`, `LCMS_Pos` 342 and `LCMS_Neg` 212; the runner reads them there before taking the positive mode as the displayed assay. Also recorded: `sd7_table_rows`, `named`, `unmatched`, `ambiguous`, `labelled`, `normalisers`, `controls`, `scored_features`, `delta` and `delta_features` (ticket 4.7), `gl8_cells_equal`, `gl8_cells_unequal`, `gl8_max_abs_diff`, `areas_input_sd7` (1 when the supplement is the input), `extracts`, `units`. The ticket's expected values (G-L2: block rows 212 / 342; named 209 / 342; unmatched 3 / 0; ambiguous 0 / 0; labelled 22 / 23; normalisers 12 / 12; scored features 190 / 319 with the deposit input, 187 / 319 with the supplement) are in `EXPECTED_COUNTS`; a difference is the ticket's G-L2 stop (reported, one correction of the script, else stop). Structure seen without running R (not a count the stage records): the supplement's repetition tables hold 213 (negative) and 342 (positive) rows, each declared standard name occurs once in them, and the deposit header lines carry 64 block columns per polarity.

## Assumptions that cannot be checked without R or the values

Each refuses loudly (an `abortPrep` class) rather than continuing.

1. **Supplement layout.** Sheet names `neg - analyte peak area` and `pos - analyte peak area`; the repetition table is the rows from the first row beginning `Name` to the row before the next one; its 64 columns are `220826.<1|2>_<neg|pos> repetiton_R<n>` (seen in the headers). The ticket says `220826.1_<well>`: the map here is by R number and the plate token is checked against the R range (`k165_mapping_changed`).
2. **Reading the sheet.** `readxl::read_excel(range = cell_limits(c(1, 1), c(NA, NA)), col_names = FALSE, col_types = "text")` is assumed to keep the sheet rows in place (a blank row 1 present), so that the "SD7 row number" of the feature id is the sheet row. If it does not, ids shift but stay unique and stable; the ticket's unmatched-row logic does not depend on them.
3. **Matching.** By equality of the 64 integer-truncated areas in R order (F7). The ticket's own count (209 of 212 negative) is the check; `compareCounts` shows it.
4. **G-L8** as written is near-tautological for matched rows (frozen-rules.md E23); `auto` takes the supplement unless a matched cell differs.
5. **Deposit format.** Tab separated, header on line 1, key `m/z_RT`, block columns `220826_<pol> repetiton3_R<n>` (seen in the headers); no other column carries a value in a block row (`k165_block_overlap`).
6. **Feature id sanitising.** The ticket says the names are already syntactic; the deposit's `m/z_RT` keys are not (a leading digit, a dot), so with the deposit as input the importer may clean them: `featureKey` and `suppliedControls` look an id up exactly and then after `janitor::make_clean_names`. The supplement's ids (`neg_<row>`) are syntactic.
7. **Pre-RUV row names.** Whether they carry `feature_id` or `annotation` is not known without a run: `suppliedControls` tries both.
8. **Import input ids** of the custom format (`IMPORT_VALUES`) are those of the harness fixture; G-L4 shows whether the route accepts them.
9. **`withr::with_seed(.rng_kind =, .rng_normal_kind =, .rng_sample_kind =)`** is used for the declared RNG kinds (withr 3.0.3 in the lockfile); not run.
10. Time and memory: tables of at most a few hundred rows by 64 columns; trivial. Not measured.

## Choices the ticket leaves open

Listed as E1 to E23 in the last section of `frozen-rules.md` (the SD7 column map, the table extent, row numbers, `areas_source`, group labels and the contrast written `B-A`, the order of the allocation draws, unit ids and counts, the missing `well`, the key form, the truth table id, the import input ids, the refusal for standards, the control list, the planting draw order, the counts rows, G-L8 as written).

## Not done here

`pre-k165.R`, `score-k165.R`, `k165PostCell`, `k165Pca`, `plot-pca-k165.R`, `coverage-k165.R`, the baseline arms' tables, `k165BowdenMap`, the planted units and their truth (the helpers `k165PlantScale`, `k165PlantDraw`, `k165Plant` are written and tested; `prepare-counts.tsv` records delta), the declarations and `colmap.tsv` as a declaration file. No R was run, so the tests have not been shown to fail before `prepare.R` exists or to pass after it; the first request that runs `val-tests.R --ticket` does both. Not done: counting or reading anything beyond file structure; downloading anything.
