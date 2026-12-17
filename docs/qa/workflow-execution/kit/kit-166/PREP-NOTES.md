# KIT-166 preparation notes (for the KIT-295 and KIT-298 ticket-side runner)

Nothing here was run: there is no R on the writing machine. `prepare.R`, `tests/test-prepare.R` and `inputs.tsv` were written blind against the harness at `docs/qa/workflow-execution/kit/kit-159/harness`, and the first job that sources them is also their first test (ticket tests, failing first, on a runner). Only file names, sizes, headers, counts and `MANIFEST.tsv` of `data/benchmark/public` were read on the laptop; no value of any deposited table was copied.

## Files

| File | What it is |
|---|---|
| `inputs.tsv` | The nine inputs of ticket 4.1 that have a `MANIFEST.tsv` row, in the harness schema: `omix_zip` (`not_permitted`, `commit = FALSE`), `zhang_af2` (CC BY 4.0) and seven MetQC data files (`metqc_metreference`, `metqc_historical`, `metqc_metinfo`, `metqc_multibatch`, `metqc_spikein`, `metqc_sample_data`, `metqc_sample_metadata`). URL, bytes and SHA-256 exactly as in the manifest; `members` empty. Not listed: the MetQC R files (no manifest row), `multibatches_rawdata.rda`, `DESCRIPTION`, `LICENSE.md`. |
| `prepare.R` | `prepareInputs`, `buildTruth`, `featureKey` (the harness contract); the ticket's helpers `k166ReadMembers`, `k166Batches`, `k166MapNames`, `k166Splits`, `k166Confounded`, `k166LeaveOut`; for the runner `workflowCall` and `suppliedControls`. Refusals `k166_member_invalid`, `k166_batch_unknown`, `k166_mapping_changed`, `k166_truth_invalid` (all also `val_error`). |
| `tests/test-prepare.R` | testthat, synthetic fixtures only (a 264-member archive as a folder of CSV files, a hand-written Additional file 2, `MetInfo` and `MetReference` as `.rda`): T166-1 to T166-5, T166-10 and the end-to-end preparation. T166-6 to T166-9 and T166-11 to T166-13 belong to `score-k166.R`, `coverage-k166.R` and the hook. |
| `frozen-rules.md`, `build_frozen_rules.py`, `prelook.md` | The freeze record (KIT-295 7.0). |

R packages used (all in `packaging/multischolar.lock.json`): readxl, janitor, cli, checkmate, digest, withr; tests also openxlsx, testthat. `msrval` is used only for the input registry (`valInputPath`, folder fallback). Neither `arrow` nor `data.table` is needed (the tables are small).

## How the runner calls it

1. `source` it into an isolated environment (`msrval::valTicketEnv("prepare.R")` does it; it skips `tests/`).
2. `prep <- env$prepareInputs(data_dir, work_dir)` builds every set of ticket 4.6 (the harness's two-argument call). The KIT-298 runner asks for `sets = c("A15", "H", "C")`, `c_levels = c(0L, 2L)`, `c_n = 10L` (the ticket's own are all families, `c(0L, 2L, 4L)`, 15). The lifecycle asks for the sets it needs (`"Z"`, one `H`, one `C` per level, `B`). `work_dir` must be the runner's private folder: every table written is a feature-level table of OMIX002260. Pass `reference_batch = <j*>` if G-M2b names a batch, and `expected_mapping_hashes` (set id to SHA-256) from the counted declaration.
3. `prep$units` is a named list keyed by the set id, which is the unit table's `run` (a K set serves two deletion rows and is run once; the harness's `valRunCell` reads `units[[run]]`). `prep$unit_table` is the table also written to `units-tl4.tsv` (`unit`, `run`, `unit_role`, `group_of`, `form`, `design`, `contrasts`, `class`, `unequal_deletion`).
4. Each unit carries `files` (`assay1` = the custom-import table, `baseline_quant` = metabolite and samples only), `design` (design A: `sample`, `group`, `batch`, plus `side` in C sets), `design_b` (design B: adds `tech_rep_group` and `replicates`), `design_path` (the sample sheet of 4.3 plus `run`), `contrasts` (`D5-D6`, `F7-D6`, `M8-D6`), `contrast_pairs`, `import_tool = "custom"`, `import_values`, `assays` (the laboratory code), `mapping_sha256`, `n_runs`.
5. For `valRunWorkflow` use `env$workflowCall(unit, route = "metab_lc", design = "A" or "B")`: `script_args` for `valActionScript(route, assays, import_tool, import_values, contrasts)`, `files` (`assay1`), `design`, and `technical_replicates` (TRUE for design B). The arm, the seed (one per set), the design gate and `roles` are the runner's. Design A must not carry `tech_rep_group` (the harness's design helper declares technical replicates when the column exists); `workflowCall` returns the right frame for each design.
6. `env$suppliedControls(feature_ids)` takes the feature identifiers of the pre-RUV state and returns `table`, `controls` (the identifiers to supply), `n_matched`, `share_matched` (of the eleven) and `unmatched` (the control names without a feature); a control that is also a reference entry is left out and listed with its reason. It needs `prepareInputs` or `buildTruth` to have run in the same process.
7. Scoring: `buildTruth(data_dir)` returns three tables named by the contrast id, each over every key of the deposited names: class `reference` (expected theta) or `spike` (expected 0) or `other`, with `truth_status` `scored`, `ambiguous` or `not_scored`. `featureKey()` maps a deposited name by rules 1 to 3 of 4.4 and needs the same process (the lookup is process state).

## Sets, units and seeds

| Family | Ids | Units | Role, class |
|---|---|---|---|
| `A15` | `A15` | 180 runs | independent, context |
| `L` | `L01` to `L15` (168 runs); `K<jj>_<kk>` (105 sets, 156 runs); `L<jj>-del<kk>` (210 unit rows, `run` = the K set) | the leave-one-batch-out sets and the deletion rows of the jackknife | full and deletion, block form, primary |
| `Z` | `Z168`, `Z156` | lifecycle-only | independent, lifecycle |
| `H` | `H01a/b` to `H10a/b` (84 runs) | seeds `166100 + i` over batches 2 to 15 | dependent, secondary |
| `B` | `B_<lab>_<bb>` (22, 12 runs) | one batch of one laboratory | independent, secondary |
| `C` | `C<s>_<ii>` (48 runs) | batch seed `166200 + i`, run seed `166300 + 100 s + i` | dependent, secondary |

Batch of run NN is ceiling(NN / 3) for every laboratory (inferred, verified by G-M2a, not by this code); sample names are `<lab>_b<bb>_<material>_<rep>` (`tl4_b02_d5_1`); the runs of a batch are in F4's order (D5, D6, F7, M8 per replicate).

## Counts the preparation records

`prepare-counts.tsv` (item, value; no feature name or value): `members` (264), `runs_<lab>`, `metabolites_<lab>`, `metabolites_complete_<lab>`, `rows_dropped_<lab>` (rows named `NA` or empty) for each of the seven laboratories; `truth_entries_<contrast>`, `truth_entries` (142), `truth_metabolites` (92); `tl4_entries_matched_<contrast>`, `tl4_entries_matched`, `tl4_metabolites_matched` (G-M3 floors 40 and 30); `tl4_names_ok`, `tl4_names_unmapped`, `tl4_names_ambiguous` and its reasons, `tl4_names_sharing_a_key` (rule 4); `controls` (11), `controls_present`, `controls_complete`, `controls_in_reference` (G-M4: 11, 10, 0); G-M1's comparison with `MetReference` as `metreference_rows`, `_shared`, `_only_tables`, `_only_metreference`, `_sign_disagreements`, `_max_abs_difference` (counted, never refused). `mapping-hashes.tsv` holds the SHA-256 of each set's `mapping.tsv` for the counted declaration. **`prepareInputs` prints nothing.** The numbers the ticket states (264; F3's runs per laboratory; 148 and 89 for T-L4; 142, 92, 47, 44, 51) are checked as refusals only where the ticket says so (members, runs per laboratory, reference counts); metabolite counts are recorded, not refused.

## Assumptions that cannot be checked without the data or the app

1. **Archive layout.** Members at the archive root, named `<T|U>-L<n>-<D5|D6|F7|M8>-<NN>.csv` (names checked against the zip listing on the laptop), a quoted two-column header `"metabolites","<stem>"` (first member's header seen), UTF-8 without a byte-order mark; a header with a BOM refuses.
2. **`MetInfo` and `MetReference` columns.** `metabolites`, `HMDBID` (seen in the serialisation) and `HMDBID`, `dataset`, `Mean` (from F5b); one object per `.rda`; a `data.table` is read as a list. `MetInfo`'s identifier classes beyond the ticket's four (OPEN CHOICE 5) are not known.
3. **Additional file 2.** Sheets `Table S1` to `Table S5`, title in row 1, header in row 2 (sheet names and header cells read on the laptop; no value read), the fold changes numeric.
4. **The app.** That the workflow's feature ids are the deposited names (the shipped duplicates step may rename a repeated name), that the custom import accepts these input ids and an empty standard pattern, that a design carrying `tech_rep_group` and `replicates` declares the technical replicates as KIT-166's `ruv_off_batchrep` needs (the helper of the harness reads `replicates` as the replicate number of the set), and that `metab_lc` is accepted for a one-assay import.
5. **R.** `withr::with_seed(seed, sample(...))` under R 4.6.1's default generator and sampler gives the draws of H and C; the tests check structure and invariants, not specific runs.
6. **Memory and time.** About 60,000 value rows, and about 210 sets of at most 148 x 180 text cells written once each. Not measured.

## Choices the ticket leaves open (also in the last section of `frozen-rules.md`, E1 to E16)

Set ids and the unit-table columns; contrast ids and one table per contrast holding both truths; the Additional file 2 layout; control matching by normalised name and the status of a control absent from `MetInfo`; the classes of identifier (six-digit pattern, missing identifier, two reference matches); the `duplicate` marker returned as `ok` by `featureKey` (the harness marks duplicates itself); a name lookup over every laboratory and the universe as (laboratory, name) pairs; the mapping hash; the order of the random draws, the first-four rule for side H and the sorted half `a`; which C levels and designs (`c_levels`, `c_n`); design B's `tech_rep_group` and `replicates`; route id and import values; text values written as deposited; laboratory codes and batch numbering of the other laboratories; G-M1's `MetReference` comparison as counts only; `members` empty in `inputs.tsv`.

## Not done here

`score-k166.R`, `plot-pca-k166.R`, `coverage-k166.R`, `tests/testthat/test-k166-*.R` beyond the preparation's, the record phase (`members-omix_zip.tsv`, the MetQC R files' hashes, G-M1 and G-M2b), G-M2a's recipe, the declarations, the lifecycle, `ruv-input.tsv`. No R was run, so the tests have not been shown to fail before `prepare.R` exists or to pass after it; the first request that runs `val-tests.R --ticket` does both.
