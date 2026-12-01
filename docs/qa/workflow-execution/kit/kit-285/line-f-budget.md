# KIT-285 line F (the stage-full dispatches): budget

Runs charged to line F so far: the cancelled first send (about 8 core-hours), (d) run 46563474111 (19.4) and the diagnostic send run 46584244111 (15.5): 42.9 core-hours before the repair send (ceiling then 52.8); the repair send 46623571938 cost 18.1: 61.0 of the raised 75.
**Coordinator's ruling, 2026-12-01: line F's ceiling rises from 52.8 to 75 core-hours.** Reason: S-4's repair rerun (the missed KIT-052 call site, `publishDIAReferenceCorrelation`) carries the settlement of the open D-1 (the rollup's writeBin sha256 across platforms) and of the `ruv_covariates` classification A to D, which the diagnostic send could not read (my recorder's lines did not reach the log). The full ledger is `runs.tsv`.
