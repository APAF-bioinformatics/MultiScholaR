# KIT-286 merge-check line: outcome (run 46713462541, request kit286-mc-3e58f975-2, kit-286 3e58f975)

Run: success; every script and every head test file ran to completion. First send (46712950997) failed at plan (requested_by too long, no result); this is re-send 1 of 3.
Runner CPU of the scripts job: AMD EPYC 7763 (all three drivers). The recorded in-process rows ran on AMD EPYC 9V74 (J1) and 9V45 (combined request); the recorded
managed rows (J3) ran on the 7763.
Cost: scripts 266.9, tests base 26.7, tests head 21.3, plan 0.9, results 0.5 = 316.3 job-minutes = 21.1 core-hours. Declared expected 245 (up to 265): 19 percent over the
upper figure on the slower CPU; ceiling 320: not exceeded (3.7 job-minutes spare). J series untouched (670.1 of 700).

## Chains (all 7 completed; every step completed, publish_ok TRUE; counts_sha256 and page_hash_sha256 equal the recorded value at every step of every chain)

| Row | CPU of record | Correlation step (rec) | Largest step (rec) | Largest peak GiB (rec) | Gate |
|---|---|---|---|---|---|
| J1 V4 DIA, in process | 9V74 | 10.1 s (8.6), peak 0.336 (0.335) | normalization-ruv 733 s (509) | 1.22 (1.24) | steps to the rollup at most 157 s, 1.22 GiB: pass |
| J1 V4DL DIA_LIMPA, in process | 9V74 | 10.1 s (8.8), 0.377 (0.379) | protein_ruv_covariates 1,104 s (763) | 1.12 (1.13) | steps to the rollup at most 388 s, 1.12 GiB: pass; the covariates step is after the rollup, outside the 900 s rule of VAL-456 |
| V4L DIA, in process | 9V45 | 10.3 s (6.6), 0.364 (0.374) | normalization-ruv 737 s (375) | 1.36 (1.37) | steps to the rollup at most 162 s: pass |
| J3 V4 DIA, managed | 7763 | 10.7 s (12.8), 0.011 (0.011) | normalization-ruv 736 s (777) | 0.45 (0.45) | 1,800 s deadline: pass |
| J3 V5a DIA, managed | 7763 | 12.7 s (12.8), 0.011 | normalization-ruv 747 s (787) | 0.44 (0.44) | pass |
| J3 V4DL DIA_LIMPA, managed | 7763 | 13.2 s (14.3), 0.002 | protein_ruv_covariates 1,092 s (1,155) | 0.77 (0.77) | pass |
| J3 V5aDL DIA_LIMPA, managed | 7763 | 13.2 s (15.3), 0.003 | protein_ruv_covariates 1,123 s (1,180) | 0.99 (0.99) | pass |

Peaks: no step on any chain is more than 10 percent (or 0.05 GiB) above its recorded peak; the largest differences are lower than recorded. Step times: on the same CPU
model (the managed rows, 7763 against 7763) every compared step is equal or 3 to 14 percent FASTER than recorded and the correlation step is 0.1 to 2.1 s faster, so the repair's
copy cost is not visible. The in-process rows (7763 against 9V74 and 9V45) are 11 to 96 percent slower on nearly every step, the correlation step by 1.3 to 3.7 s (+15, +15,
+56 percent, the same ratio as the steps around it: V4 +11 to +26, V4DL +12 to +45, V4L +23 to +96); this is the CPU model (INFERRED: no same-model in-process comparison
exists). The coordinator's 10 percent rule on step time is therefore tripped on the in-process rows and is reported, not judged.

## Tests, base (4367251e) against head (3e58f975); one shard each; no R CMD check

| File | Base p/f/e/s | Head p/f/e/s | Verdict |
|---|---|---|---|
| test-kit286-dia-size-ceiling.R | 17/9/7/0 failed | 68/0/0/0 ok | fixed (the base fails where the ticket says) |
| test-kit286-qvalue-result.R | 3/1/0/0 failed | 4/0/0/0 ok (12 warnings, the named ones) | fixed |
| test-workflow-checkpoint-dia-state.R | 174/0/0/4 | 174/0/0/4 | same |
| test-workflow-saved-qc-rollup.R | 59/0/0/1 | 59/0/0/1 | same |
| test-workflow-partitions.R | 440/0/0/2 | 440/0/0/2 | same |
| test-workflow-figure-paths.R | 185/0/0/0 | 185/0/0/0 | same |

No file fails on head; new-failure 0. The head counts equal the predictions. Records copied to `mc/` (chain-steps, stores, env per driver, test tables).
