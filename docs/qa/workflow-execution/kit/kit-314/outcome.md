# KIT-314 Part A outcome (implementer's draft)

Head 91d97960d88a874f9b42321cd8851e17db85ab74 on kit-314 (base b89778cac). Runs in runs.tsv, spend in spend.tsv (job minutes x 4 / 60).

- New file (47317600896): base 13 passed / 15 failed / 16 errors, head 122/0/0: a real fail-first, fixed.
- R CMD check (47317590706): six findings, identical on base and head; nothing new.
- Dependents (47317595517): 35 files, 32 same, 3 new failures, none changed. One line per new failure, all predicted UI digest drift (predictions.md), re-recorded at VAL-410:
  - test-omic-design-module.R, 12 failures: exactly the 12 `expect_identical` digest lines (lipid frame and builder x4 incl. the lipid-text reconstruction, trx frame x2 and builder, metab frame x2 and builder x2); no behaviour assertion among them (compare-failures.txt read line by line).
  - test-prot-04b-design-server-shared.R, 2 failures: the frozen proteomics builder and frame UI digests (w6ProtDesignFrozen$builder, $frame).
  - test-applets-direct-shared.R, 1 failure: the design applet html sha256.
- test-kit247-design-resave.R timed out on both sides: request defect (45-minute limit below the recorded need of 45-71 minutes), not a result; re-sent once under VAL-54 with a 90-minute limit (see runs.tsv).

## Spend
Part A engineering total about 32 core-h (dependents 27.1, check 3.4, new file 1.5), above my stated 25 core-h ceiling and well above my 4 to 8 estimate for the dependents (the timed-out kit247 file and long shards on both sides dominate). It is inside the 77 core-h ticket ceiling, which leaves about 45 for Part B and the merged head.

## Open
Part B (options, variant, registries, record, readers, DA term, T3-T8) needs KIT-315 merged for lipid/metab. Part C tables are described in the report.

## Draft strings for the owner (VAL-560 F)

Part A:
1. Label "Batch, plate or plex (optional):" (R/mod_omic_design_builder.R:82)
2. Help text "Give the selected samples the batch, plate or plex they were run in. Either every sample has one or none does. Assign with the box empty to remove it from the selected samples." (R/mod_omic_design_builder.R:83-84)
3. Button "Assign batch" (R/mod_omic_design_builder.R:85)
4. Notification "Batch assigned to N sample(s)." (R/mod_omic_design_builder.R:680)
5. Notification "Batch removed from N sample(s)." (R/mod_omic_design_builder.R:680)
6. Refusal "The design was not saved: a batch, plate or plex is entered for some samples but not for <runs>. Enter it for every sample, or remove it from all of them." (R/func_omics_design_shared.R:662)

Part B (slice 1): catalogue labels, descriptions and tooltips for batch_in_model and groups_all_features_batch, the pending note "Not yet checked on our simulations.", and the texts batch_aliased, batch_too_few_df, batch_combined_too_few_df, batch_supplied_list, design_batch_in_model, design_groups_all_features_batch, all in R/utils_omic_gui_config.R. Later slices add theirs here.

Part B classic slice: refusal and step-reason texts are listed in predictions-part-b-classic.md (last section); to be merged here at close.

IA-01 closed: the kit247 re-send (47335205828, 90-minute limit) gave base 190/0 and head 190/0, same, as predicted; cost 10.37 core-h. Spend recorded in spend.tsv: 61.29 core-h to date (before the merged dependents run and check).

Part B merged runs on 24c6c8a6 (head, all three compute slices) against b89778ca: dependents 47342769897 clean (59 same; test-omic-norm-ruv-design.R 1159/0 to 1214/0 from the added expectations; no new failure) and R CMD check 47342764519 clean (the same 6 findings on both sides), both as predicted. Spend to date 99.66 core-h of the 117 engineering ceiling (the merged dependents 35.07, above the 30 projected; the check 3.30). Lipid/metab wiring waits for KIT-312 and KIT-315 to land together.
