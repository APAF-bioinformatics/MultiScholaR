# VAL-643 badge follow-up: predictions (written before the run)
Head 85998b87c (lipmet-default-dprime); base f69dcf4cb = staging 09975b0a7 plus the head's test files, no code change.
Files: test-val643-lipid-metab-default-ruv.R, test-kit315-lipid-metab-ruv-panel.R.
Base: both files fail (no groups_all_features pre-selection, `hidden_tier_labels` set, no recommended badge). Head: both pass, 0 failures; no new-failure verdict.
Ceiling: about 1.5 core-h of the 12 (A and B are about 10). One send.

## Outcome (added 2026-12-06)
Run C (47547513843): held. Both files failed on base and passed on head (246/0).
