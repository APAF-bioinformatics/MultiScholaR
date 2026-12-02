# 0.9.1 release checkpoint: outcome

Release commit `c1cbbfe6663f24992945c23441167cf1e5e9221a` (branch `release-091`). Predictions: `checkpoint-predictions.md` and `.tsv`, committed at `13f3050b` before any request. No tag is made; the tag awaits the owner's word.

| run | what | job minutes | core-hours |
|---|---|---|---|
| 46814130429 | tiny install check (`test-app-shell-shared.R`, head only) | 10.6 | 0.7 |
| 46816339566 | full suite, head only, 20 shards, one process per file, 558 files, 05:20 to 06:59 UTC | 921.6 | 61.4 |

Total 62.1 core-hours of the 90 ceiling (expected 62). All 20 shard jobs succeeded; no crash, no timeout. Per-file table: `checkpoint-tests-head.tsv`; classification: `checkpoint-classification.tsv`; failing expectations: `checkpoint-failures.txt`.

**Result.** 513 files ok, 45 failed (the failures are the base's known ones). 548 files equal their prediction or sit on an expected-to-move list with exactly the predicted counts; 10 rows differ from the prediction file, all explained:
- **12 expected-moved files** (KIT-301 six, KIT-303 one, KIT-304 five), each with exactly the predicted counts.
- **5 `staging-known` rows differ from my prediction but equal the KIT-285 base exactly**: `test-module-ci-trx-norm` 63/1 (predicted 59/2), `test-module-ci-trx-da` 52/1 (48/2), `test-module-ci-trx-summary` 87/1 (83/2), `test-trx-da-without-ruv` 103/0 (95/2), `test-kit274-trx-no-ruv-export` 84/0 (72/3). My prediction took the values the KIT-301/303/304 runs read on staging; those runs were sent with `extra_packages: ["sva"]` (the KIT-304 requests) or in dependents sets, and the checkpoint request, like the KIT-285 one, has none. The difference is in the prediction, not in the code: against the stated base these five are `same`. Cause of the staging values not established.
- **1 new file with a larger count**: `test-kit305-ruv-failed-run-stops.R` 163/0 against the predicted 149/0 (flagged as not firm; the file grew with the repair passes); 0 failed.
- **3 `same-watch` files** (`test-kit129-run-path` 711/0, `test-kit224-ruv-feature-levels`, `test-kit220-da-threshold-consumers`): as at the base, not the staging values.
