# KIT-314 Part B: the dependents failures of 47337296940, the expectation updates, and the merged run (predictions, committed before the requests)

## Classification of every failing line of compare-failures.txt (47337296940, head 732457fb against b89778ca)

All are (a): an enumeration of the catalogue (or of `TRX_RUV_DESIGNS`) that now holds the two ticket ids; none is (b).

| Test | Line | Mechanism | Class |
|---|---|---|---|
| test-omic-norm-ruv-design.R "every omic carries the preset table" | `names(options)` not identical (proteomics.classic, .dia_limpa, transcriptomics.genes) | the three tables carry two more rows after `first_pass_nulls`; lipidomics and metabolomics carry none (`batch_options = FALSE`) | a |
| same file "each measured figure is the ticket's" | `sum(statuses == "pending")` 6, expected 0 | the two new rows x three tables are pending ("Not yet checked on our simulations"); no figure is claimed | a |
| same file "each design offers the k rules" | `option[["k_rule"]]` is `num_sv_be`, expected NULL; `option$k_rules` actual `num_sv_be`,`user` or empty, expected NULL (6 lines) | the test iterates every catalogue row and looks each up in `ruvDesignKRules`, which has no entry for the two new ids (a lookup of a missing name is NULL); the rows' own k rules are the combined option's `num_sv_be`/`user` and the batch alone's none | a |
| same file "the k rule's choices follow the selected design" | `shown[[i]]` subscript out of bounds (error), then 6 `grepl` FALSE, then `values` not identical | the test compares the panel's updated radio choices with the raw catalogue table; the panel leaves the two rows out while no batch is declared (this test declares none; T4), so 6 choices were shown against 8 catalogue rows | a |
| test-trx-ruv-designs.R W4 | `TRX_RUV_DESIGNS` not identical to the frozen vector | the ticket adds the two ids to the vector | a |

The 7 other failures of test-trx-ruv-designs.R are on base as well (the stored corpus-manifest digest, `trxDeclReference("trx_edge_12")`); not touched.

## The shipped-app guard (T7)

With the option unset the shipped app shows no new row, choice or text: test-kit314-batch-options.R T3/T7 ("shipped (option unset) and FALSE: the options are absent in every table; TRUE: present once a batch is declared") passes on head (109/0, run 47337302475), and every gate-off UI test of the dependents (the html and panel-digest tests of test-omic-norm-ruv-design.R and test-omic-gui-config.R) is `same`. The catalogue drift stays in the catalogue: the rows reach a panel only through `omicNormRuvMarkTable`, which drops them unless the gate is explicitly TRUE and a batch is declared; the "k rule's choices" test above is the same drop seen with the gate on and no batch.

## Expectation updates (as part of this ticket's change)

- tests/testthat/test-omic-norm-ruv-design.R: new `ruvDesignBatchIds`; `ruvDesignKRules` gains `batch_in_model` and `groups_all_features_batch`; the preset test inserts the two ids after `first_pass_nulls` in every table but lipidomics and metabolomics; the pending count is 6, and those are the two ids once per table in three tables; the k-rule-choices test compares with the table minus the two ids (none is declared).
- tests/testthat/test-trx-ruv-designs.R: the `TRX_RUV_DESIGNS` expectation names the two ids.

Predicted after the update: test-omic-norm-ruv-design.R head 0 failed, 0 errors (base 1159/0/0); test-trx-ruv-designs.R head = base (345 passed, 7 failed, the pre-existing digest failures).

## The merged dependents run (60 files)

Files: the 18 of the slice 1 request plus every file that reads the functions the three routes changed (classic, limpa and transcriptomics RUV, DA, run path, record, readers, request builders), including test-kit129-run-path.R; `test-kit247-design-resave.R` carries `file_timeouts` 90 (not in the set; set as the instruction requires of every request). Head: the commit that holds this file; base b89778cac9432de47788a43419720b189b60ac67; 8 shards.
Predicted: every file `same` except the two above, which pass on head with the updated expectations. A regression in any other file is attributable to a slice: the failing expectation is matched to the slice whose code the test reads (classic: DA/record/readers/`diaNormalizationOperation`; limpa: `diaRuvCovariatesOperation` and the dpcDE path; transcriptomics: `trx_ruv_grid`, `trxDaFormula`). Known risk named in advance: tests that enumerate `RUV_DESIGN_RECORD_FIELDS` or `names(ruvDesignRecordFields())` (the set gains `ruv_batch_column`), `workflowRuvDaMethodOfArgs` codes, `PROT_RUV_MODEL_DESIGNS`, and the stored-reference digests (accepted until VAL-410).

## R CMD check, against b89778cac9432de47788a43419720b189b60ac67

Predicted: the 6 findings of Part A's check identical on base and head (47317590706); no new finding. Possible new finding named in advance: none expected; a `no visible binding` or an undocumented argument in a function I changed would be one (internal functions are `@noRd`).

## Cost projection (ceiling 117 core-h)

Spent so far: 50.92 core-h across the runs recorded in spend.tsv (Part A 32.07; slice 1 failed pair 5.56; the five re-send and new-file runs 13.29), plus the kit247 re-send (running, not yet counted; at most about 10). The merged run is projected at about 30 (the slice 1 18 files cost 7.7; the Part A 35-file run cost 27.1 with two 45-minute timeouts) and the check at 3.4: projected total about 95, below 117. If the projection passes 117 I stop and report.
