# VAL-643 run B classification: predictions (written before the run)
Base 09975b0a7 (v0.9-staging, original tests) versus head 75605aa65. Seven files that failed on head in run B (47547068103).
- test-kit294-lipid-metab-ruv-default.R: passes on head (pin fixed in 75605aa65); passes on base too (the base test still pins Skip and the base code pre-selects it). Caused by the change only in its old form; fixed.
- test-omic-norm-module.R: fails on head only for the lipid and metab norm-tab HTML digests (frozen UI reference moves, caused by the change); on base passes for every tab; the trx-profile and the other parts identical to base.
- test-gui-entry-lipidomics.R and test-gui-entry-metabolomics.R: expected the same failures on base (an extra `ruv_control_list_count` output, not caused by the pre-selection): pre-existing. If base passes them, they are caused by the change.
- test-kit129-run-path.R, test-kit220-da-threshold-consumers.R, test-kit224-ruv-feature-levels.R: the transcriptomics `trx_edge_12` oracle; expected identical failures on base: pre-existing.
Budget: the ceiling was raised by the coordinator to 19 core-h (decision 2026-12-06). A, B, C used 13.76 core-h (over the earlier 12). This run is projected at about 5. One send.

## Outcome (added 2026-12-06)
Run 47551751461: held for kit294 (66/0 both sides) and the gui-entry and trx files (identical on base; the trx ones are manifest-hash mismatches, the request lacked MULTISCHOLAR_TRX_MANIFEST_NOTE=1). Missed for test-omic-norm-module: base was 550/89 (the part (a) digests and the (b) captures already failed) and head 476/163, 74 caused by the driver assumption of default Skip. Cost 14.09 core-h against about 5.
