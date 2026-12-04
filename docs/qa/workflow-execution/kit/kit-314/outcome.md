# KIT-314 Part A outcome (implementer's draft)

Head 91d97960d88a874f9b42321cd8851e17db85ab74 on kit-314 (base b89778cac). Runs in runs.tsv, spend in spend.tsv (job minutes x 4 / 60).

- New file (47317600896): base 13 passed / 15 failed / 16 errors, head 122/0/0: a real fail-first, fixed.
- R CMD check (47317590706): six findings, identical on base and head; nothing new.
- Dependents (47317595517): 35 files, 32 same, 3 new failures, none changed. One line per new failure, all predicted UI digest drift (predictions.md), re-recorded at VAL-410:
  - test-omic-design-module.R, 12 failures: exactly the 12 `expect_identical` digest lines (lipid frame and builder x4 incl. the lipid-text reconstruction, trx frame x2 and builder, metab frame x2 and builder x2); no behaviour assertion among them (compare-failures.txt read line by line).
  - test-prot-04b-design-server-shared.R, 2 failures: the frozen proteomics builder and frame UI digests (w6ProtDesignFrozen$builder, $frame).
  - test-applets-direct-shared.R, 1 failure: the design applet html sha256.
- test-kit247-design-resave.R timed out on both sides: pre-existing, not caused by Part A.

## Spend
Part A engineering total about 32 core-h (dependents 27.1, check 3.4, new file 1.5), above my stated 25 core-h ceiling and well above my 4 to 8 estimate for the dependents (the timed-out kit247 file and long shards on both sides dominate). It is inside the 77 core-h ticket ceiling, which leaves about 45 for Part B and the merged head.

## Open
Part B (options, variant, registries, record, readers, DA term, T3-T8) needs KIT-315 merged for lipid/metab. Part C tables are described in the report.
