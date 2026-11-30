# KIT-288 and KIT-289 predictions (one file, both tickets; committed before the request)

Combined run arrangement (coordinator's ruling on the plan audit `AUDIT-KIT-288-289-plan-20261130`, section 3): one request
per run for both tickets, branch `kit-288-289`, one commit per ticket. Rows and counts: `predictions.tsv` (column `ticket`).

- Commits: T tests only (both tickets), A KIT-288 fix, B KIT-289 fix, then docs.
- R1: head = T alone (`base_commit` none: T's R code is staging's, so the new tests meet the old code), files
  `test-trx-publication.R` and `test-kit289-failure-notice-hints.R`, no check. Purpose: the new tests fail by value.
- R2: base = T, head = B (both fixes); 29 files (KIT-288's seven, the audit's four more (F288-03), KIT-289's 17 without
  `test-kit266-limpa-combined-qc-figure.R` (coordinator's ruling on F289-04), the new file); 3 shards per side; R CMD check on both
  sides; `file_timeouts` `test-prot-norm-core.R` 60. Expected check: identical on both sides.
- Stop rules (VAL-54): any unpredicted verdict = stop and hand back, no fix, no re-send. A mechanics failure with no result judged
  may be fixed and re-sent (at most three per item). One correction pass per ticket, separate budgets.
- Stored references that move and wait for the re-record: `tests/testdata/gui-entry/trx_screen.json` lines 1246, 1420, 1591,
  1757, 1935, 2129, 2333 (the `transcriptomics_workflow-de-volcano_glimma` `<ui>` hash). The notebook
  `dev/distributable/plans/transcriptomics_workflow.rmd:684` and `tools/profiling/` (TRX_NOTEBOOK_SHA256, product map row 373)
  are not edited.
- N6 of KIT-289 as the ticket drafted it (end to end on the heavy fixture) is dropped; the file's N6 and N7 are the audit's
  parity row (F289-03 a: "Caused by") and the colour-code row (F289-03 b: ansi_strip), both fail on the base by value.
- Ceiling: 73.3 core-hours for both tickets together; expected 27.3 (job-minutes x 4 / 60).
