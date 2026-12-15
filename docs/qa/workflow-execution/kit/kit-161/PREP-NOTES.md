# KIT-161 preparation notes (for the KIT-295 ticket-side runner)

Nothing here was run: there is no R on the writing machine. `prepare.R` and `tests/test-prepare.R` were written blind against the harness at `docs/qa/workflow-execution/kit/kit-159/harness`, and the first job that sources them is also their first test (ticket tests, failing first, on a runner). Only the column names (first line) of the public `proteinGroups.txt`, the two `combined_protein.tsv` files and the two `experiment_annotation.tsv` files were read on the laptop; no value of any data file was read.

The structure, helper names and conventions follow `kit-160/` (`prepareInputs`, `buildTruth`, `featureKey`, `inTaxon`, `workflowCall`, `suppliedControls`, `prepare-counts.tsv`, `key-species.tsv`). The differences, all forced by this ticket having three data sets and two zip archives, are listed under "Where this differs from kit-160".

## Files

| File | What it is |
|---|---|
| `inputs.tsv` | Four rows in the harness schema (`cox_zip`, `ionstar_zip`, `fasta_human`, `fasta_ecoli`), URL, bytes, SHA-256 and accession exactly as in `data/benchmark/public/MANIFEST.tsv`. `redistribution` is `not_permitted` for Cox (the ticket's 4.1; MANIFEST says `unknown`) and `permitted` for the CC0 IonStar rows. The two zip rows carry `members` = the name of a `members-<role>.tsv` file. |
| `members-cox_zip.tsv`, `members-ionstar_zip.tsv` | The `member, sha256, bytes` files `msrval::valReadMembers` reads (beside `inputs.tsv`): Cox `proteinGroups.txt` (27,782,803 B) and `parameters.txt` (1,878 B); IonStar the `combined_protein.tsv` and `experiment_annotation.tsv` of `IonQuant_Normed_Pip1` and of `IonQuant_Normed_NoPip` (member paths as inside the archive, `IonStar_Results-FragPipe/...`). |
| `prepare.R` | The harness contract and the runner helpers. |
| `tests/test-prepare.R` | testthat file with synthetic fixtures only. It covers the species rules of 5.3.3 on hand-made headers and organism strings, both IonStar truths and the total-protein frame (to 1e-12 against an independent form and to the printed four decimals), `featureKey`, `inTaxon`, controls, the designs, the units and their files, the counts and the refusals. The ticket's tests of the scoring code (S6, G-FF, G-slope, G-cal, the outcome table, the baselines, F6, R0b, `prelook.R`) belong to `score-k161.R` and are not here. |
| `frozen-rules.md`, `build_frozen_rules.py`, `prelook.md` | The freeze record (KIT-295 7.0). |

R packages used (all in `packaging/multischolar.lock.json`): checkmate, cli (and base `utils`); tests also withr, testthat. `arrow`, `dplyr`, `readxl` and `janitor` are not needed here (the tables are text). `msrval` is used for `valUnitsDropReplicate` (leave-one-slot-out designs), for `valInputPath` (the harness's input registry, with a folder fallback) and in one test for `valBlindTruth`; the tests that need it skip when it is not installed.

## How the runner calls it

1. Fetch. Cox: `msrval::valFetchInputs(manifest, dest, roles = c("cox_zip"))` downloads the 38 MB zip whole, checks it and extracts and verifies the two members into `<dest>/pxd000279/cox_zip-members/`. FASTAs (both data sets): the roles `fasta_human`, `fasta_ecoli` through the same call. **IonStar is not fetched through `valFetchInputs`** (KIT-295 3.2 item 2: the zip is not downloaded whole): the runner's range reader writes the members it needs to `<dest>/pxd057758/ionstar_zip-members/<member path>` (exactly the layout `valExtractMembers` gives), after which `prepare.R`'s folder fallback finds them whether or not the harness registry knows the role. What the range reader must do:
   1. `HEAD` the zip: `Content-Length` must be 4,002,184,189 and the server must answer `Accept-Ranges: bytes` (gate F-R; if not, the runner falls back to the per-job resumed full download and `valFetchInputs`, which then verifies the whole-zip SHA-256 of `inputs.tsv`).
   2. Read the tail of the archive (the zip is under 4 GiB, so the end-of-central-directory record is not ZIP64; a ZIP64 locator in the last 64 KiB is a stop), then the central directory it points to.
   3. Locate the members by exact name. For `ion1` the two Pip1 members; `ion0` adds the two NoPip members (not run by the stage). For each: read the 30-byte local header at its offset to get the name and extra-field lengths, read exactly the compressed bytes (size from the central directory), inflate (method 8 raw deflate, or stored), and check the inflated size and CRC-32 against the central directory.
   4. Check each inflated member's size and SHA-256 against `members-ionstar_zip.tsv`; a mismatch is `val_input_hash_mismatch` (instrument failure, VAL-54). The SHA-256 of the whole zip in `inputs.tsv` is not checkable by this route and is the record's reference only.
   5. Resume a dropped member from the bytes already received (HTTP Range) and re-check; msrval is not edited.
2. `source` `prepare.R` into an isolated environment (`msrval::valTicketEnv("prepare.R")` skips `tests/`).
3. `prep <- env$prepareInputs(data_dir, work_dir, datasets = c("cox", "ion1"))`. The harness itself calls it with two arguments, which builds all three data sets, `ion0` included (a third argument is the KIT-295 runner's option). `prep$units` is a named list of 4 Cox units and 7 `ion1` units.
4. In every other process that scores or runs a cell, `inTaxon`, `featureKey` and `suppliedControls` need the key tables: call `env$prepareInputs(...)` there too, or the cheaper `env$loadKeyState(data_dir, "cox")` (reads one table, a few seconds). They abort with `val_spec_invalid` otherwise.
5. The unit entry (the names are those of the harness cell runner, as in kit-160): `dataset`, `unit`, `unit_role` (`full`, `deletion`, `half`), `slot`, `route`, `files` (`search_results` = the unit's import file, `fasta` = the concatenated search FASTA, `baseline_quant`), `design` (`sample`, `group`, `replicate`, `run`), `design_path`, `contrasts` (`<g1>-<g2>`), `contrast_pairs`, `import_tool` (`maxquant` or `fragpipe`), `import_values = list()`, `assays = NULL`, `accessions`.
6. `env$workflowCall(unit)` returns `script_args` (for `valActionScript(route, import_tool, import_values, contrasts = <pairs>)`), `files` (`search_results`, `fasta`), `design` (`sample`, `group`) and `forced_inputs` (`mixed_species_fasta = TRUE`, with its reason; ticket 2.4, 5.4). The route is the unit's: `prot_lfq` for Cox, `prot_lfq_fragpipe` for IonStar; a different route is refused. The runner supplies the arm, the seed (one per set), the UniProt cache and annotation rule (`accessions` from the unit, `in_taxon = function(a) env$inTaxon(a, dataset, taxon_id)`), `roles` for supplied controls, and `technical_replicates = FALSE` (no technical-replicate structure is declared, ticket 5.4). `forced_inputs` is left out of the unit so the setting is declared once, as in kit-160.
7. Supplied controls (KIT-295 4.6): `env$suppliedControls(feature_ids, dataset)` takes the feature identifiers of the pre-RUV state (wave 1's `matrix_pre_ruv.tsv`) and returns `table` (every feature with `key`, `status`, `species`, `is_control`, `reason`), `controls`, `n_matched` and `share_matched`. The constant component of both data sets is the **human background**: a control is a feature that maps (by `featureKey`) to exactly one row whose species is human and whose truth status is `scored`; rows of more than one species (`ambiguous`), decoys, contaminants and site-only rows, features that map to no row or to several, are listed with their reason, none dropped silently. The share is large on Cox (about 70 percent of the table, 4,608 of 6,694 rows by the ticket's count): the runner labels that list near-oracle (KIT-295 3.3 item 2). The ticket (KIT-161) declares no control list of its own.
8. Scoring: `env$buildTruth(data_dir, datasets)` returns one table per data set, contrast and reading, named `<dataset>:<contrast>:<reading>`: `cox:H-L:human_constant`; `ion1:E-A:share`, `ion1:E-A:fold`, `ion1:E-A:total` and likewise for the other nine contrasts (30 tables for `ion1`; `ion0` the same; the total-protein frame is the ticket's secondary reading and the stage does not score it). Each table is scored on its own contrast. For the stage's truth accuracy (KIT-295 6.4.1) IonStar is scored under `share` and `fold` side by side, Cox under `human_constant`. Columns `key, class, expected, truth_status, reason`.
9. `featureKey(feature_id, arm, dataset)`: baselines and the universe (`arm` NA or starting `baseline`) are the identity; a workflow arm's identifier is mapped as ticket 5.3.5 says. The harness gives no data set, so either pass `dataset` or call `env$useDataset("cox")` before scoring that data set's arm tables; with one data set built it needs neither.

## Units and files written (under `work_dir`)

`search.fasta` (human then E. coli, both data sets); per data set `<dataset>/key-species.tsv` (key, species by the rule, truth status, reason, annotation species, and the flags or prefixes); `prepare-counts.tsv`; and per unit `<dataset>/<unit>/<member file name>` (the import file), `baseline-quant.tsv` (the deposited quantities, unchanged, by key), `design.tsv` (`run, sample, group, replicate, raw_file`) and `contrasts.tsv`.

| Data set | Table | Route | Groups, samples | Contrasts | Units |
|---|---|---|---|---|---|
| `cox` | PXD000279 `proteinGroups.txt` | `prot_lfq`, `maxquant` | H, L; `H1` to `L3` | `H-L` | `cox-full`, `cox-d1`, `cox-d2`, `cox-d3` |
| `ion1` | IonStar `Pip1` `combined_protein.tsv` | `prot_lfq_fragpipe`, `fragpipe` | A to E; `A_1` to `E_4` | ten, `E-A` first | `ion1-full`, `ion1-d1` to `ion1-d4`, `ion1-h12`, `ion1-h34` |
| `ion0` | IonStar `NoPip` | same | same | same | `ion0-full` |

The full unit's import file is the member copied unchanged. Any other unit's import file is the table without the per-sample columns of the omitted samples (Cox: names ending in a blank and the sample label; IonStar: names starting with the sample label and a blank), every row kept, written tab-separated (the Cox original is CR LF; the subset has LF). The lifecycle's units (ticket 8.1 F7) are `cox-d3` (H1, H2 against L1, L2) and `ion1-h12`, `ion1-h34`.

## Counts the preparation records, and the print-size check

`prepare-counts.tsv` has columns `dataset, item, value`; items per data set: `protein_groups` (the number of keys of the table), `keys_human`, `keys_ecoli`, `keys_ambiguous`, `keys_excluded`, `accessions`, one `reason: <reason>` item per exclusion reason, Cox's `rows_reverse`, `rows_contaminant`, `rows_site`, `rows_decoy_member`, IonStar's `rows_contam_prefix` and `rows_cont_prefix` (the count F1 and decision 7 need; the rule is not applied to it), and `units`. **`prepareInputs` prints nothing**; the counts are in the file and in the returned `counts`.

KIT-295 9.5 item 21 assumes IonStar has fewer than 10,000 protein groups (4-digit counts) and lists Cox at 6,694 rows: the runner reads `protein_groups` for `ion1` (and `ion0`) from `prepare-counts.tsv` and checks it is below 10,000 before the print-size regression check; `cox` should read 6,694 (the ticket's own count of rows, 2.1). The `ion1` count is not known before this runs (the ticket's `NoPip` file has 5,813 rows; `Pip1` was never opened).

## Where this differs from kit-160

- `prepare-counts.tsv` has a `dataset` column (three data sets in one file).
- `features` has `assay` = the data set id; the key universe is per data set (the harness maps each assay's features separately).
- Truth table ids are `<dataset>:<contrast>:<reading>` (kit-160 used the contrast id): several data sets and readings share a contrast id.
- `featureKey` takes an optional `dataset` and `suppliedControls`/`inTaxon` take one (kit-160 had one data set); `useDataset()` is new.
- No parquet: the inputs are text tables; a unit's import file is a table, not a report subset.
- Units add `route`; the group labels are the ticket's own letters (no hyphen to escape), and the sample names are the labels of the file (no `janitor::make_clean_names`).

## Assumptions that cannot be checked without the data

Each refuses loudly rather than continuing, except where noted.

1. **Column names.** Seen in the public headers: Cox `id`, `Protein IDs`, `Majority protein IDs`, `Fasta headers`, `Only identified by site`, `Reverse`, `Contaminant` and `LFQ intensity H1` to `L3`; IonStar (both `Pip1` and `NoPip`, 115 columns each) `Protein`, `Protein ID`, `Organism`, `Indistinguishable Proteins` and 20 `<A_1..E_4> MaxLFQ Intensity`; the annotation `file, sample, sample_name, condition, replicate`. The design takes the sample names from the table's own columns and requires one annotation column to hold exactly those 20 names; which annotation column that is was not read (a refusal if none does).
2. **`Fasta headers` layout** (Cox). Tokens are split on `;`. The headers of the majority members are taken by position among `Protein IDs` when the header count equals the `Protein IDs` count, or all headers when it equals the majority count; any other count is "header missing". A real file whose headers carry `;` inside a description, or are fewer than `Protein IDs` for another reason, would make rows `excluded` for "header missing" in numbers the ticket's counts (4,608 human only, 1,880 E. coli only, 155 and 51 with decoy and contaminant members) will show; F2's and F6's counts are the check.
3. **`Indistinguishable Proteins` delimiter** (IonStar). Split on commas, semicolons and blanks; only tokens of the form of an entry name (`ALBU_HUMAN`, optionally after `sp|ACC|`) are read for a species. A different delimiter or format can only make the "member of another species" rule fire less, never more.
4. **`Organism` values** are exactly `Homo sapiens` and `Escherichia coli (strain K12)`; anything else is "contaminant species" (the ticket's F1 checks that no other value than the declared ones occurs besides the seven contaminant organisms of `NoPip`).
5. **Key uniqueness**: Cox `id`, IonStar `Protein ID`; a repeat refuses (`val_spec_invalid`).
6. **Memory and time.** Tables are read as text (`read.delim`, 27.8 MB with 112 columns for Cox); a few seconds and well under 1 GB each. Not measured. The key index of Cox is built with `split`.
7. **The direction of Cox.** `H-L` is expected positive (E. coli 30 against 10 microgram) if H is the 30 microgram mix; the ticket's gate F6 settles the sign on the data before any arm. This preparation does not check it.

## Choices the ticket leaves open (also in the last section of `frozen-rules.md`)

Eighteen are listed there (E.1 to E.18): unit ids (`d<r>`, `h12`, `h34`); contrast order; sample names as the file's labels; truth table ids and the class of a non-zero human value; precedence of exclusion reasons; "member of neither species"; the header-position and delimiter readings; the subsetting of import files; `annotation.accessions`; `inTaxon` for 9606 only and FALSE for decoy or contaminant rows; the baseline table; `raw_file` carried, not interpreted; `ion0` only on request; the human control list; **the file name `prelook.md` is claimed by both this stage's record and the ticket's own 2.3 item 1**; and the dataset argument of `featureKey`.

## Not done here

`score-k161.R`, `prelook.R`, `tests/test-score-k161.R`, `tests/test-coverage-k161.R`, the declarations, R0, R0b, `draft-inputs.tsv`, the UniProt cache and the `lifecycle_units` declaration: outside this work item, and the ticket's own `published`-arm function (its input is `baseline-quant.tsv` with `key-species.tsv`). No R was run, so the tests have not been shown to fail before `prepare.R` exists or to pass after it; the first request that runs `val-tests.R --ticket` does both. No download was made and no data value read.
