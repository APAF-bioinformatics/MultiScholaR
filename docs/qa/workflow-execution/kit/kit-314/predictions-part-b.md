# KIT-314 Part B, slice 1 (panel and gate; proteomics classic, limpa, transcriptomics): predictions, frozen before the run

Work item: the two option ids (`batch_in_model`, `groups_all_features_batch`) as catalogue rows and pending table rows, the gate (`omicGuiRuvBatchOptionsEnabled`: the panel option set explicitly to TRUE), availability from `omicBatchDeclaration` (estimable open; aliased and too_few_df closed with the pairs; the combined option's own k = 1 rule; a supplied list closes both), the kept choice (T5), the run choice carrying `ruv_batch_column`, the schema (`norm_ruv_designs_optional`), the record texts. Files: `R/utils_omic_gui_config.R`, `R/mod_omic_norm_panels.R`, `tests/testthat/test-kit314-batch-options.R`. Not in this slice: the variant, registries, record fields and readers, DA term, extended k limit, request builders (slice 2); lipidomics and metabolomics (after KIT-315: their tables carry no batch row, `batch_options = FALSE`).

## New file `test-kit314-batch-options.R` (base = b89778cac plus only the file)
- Fail on base: every test that calls `omicGuiRuvBatchOptionsEnabled`, `omicBatchDeclaration`, the `batch` or `supplied` arguments of `omicNormRuvMarkTable`, `omicNormRuvChoiceKept` or reads the new rows (errors by name; T3 x6, T4 declared, T5, T8, the run choice).
- Pass on base (guard): T4 "without a batch argument the pre-selection and the recommended tier are the 0.9.1 ones".
- All pass on head.

## Dependents (head against b89778cac), 20 files named in the request
Same, except where a test enumerates a table's option ids or the texts vector (`omicGuiRuvTexts` gains four names; every table gains two rows): any such difference is named by the run and read per expectation. Stored panel-text digests of the RUV tables (if any file holds them) drift by the two new rows and their texts (section 7 of the ticket), re-recorded at VAL-410. `test-kit129-run-path.R` (the heaviest) is not in this slice: no run-path code changes; it joins the merged-head dependents with a 10 minute timeout for `test-kit247-design-resave.R` (coordinator's budget decision).

## Cost
New file about 1.0 core-h (base+file pair); 20 dependents about 8 core-h. Slice total about 9 core-h of the 45 left for Part B and the merged head. R CMD check once, at the end of Part B.
