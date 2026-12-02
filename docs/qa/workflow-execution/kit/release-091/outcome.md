# 0.9.1 release checkpoint: outcome

Release commit `c1cbbfe6663f24992945c23441167cf1e5e9221a` (branch `release-091`). Predictions: `checkpoint-predictions.md` and `.tsv`, committed at `13f3050b` before any request. No tag is made; the tag awaits the owner's word.

| run | what | job minutes | core-hours |
|---|---|---|---|
| 46814130429 | tiny install check (`test-app-shell-shared.R`, head only) | 10.6 | 0.7 |
| 46816339566 | full suite, head only, 20 shards, one process per file, 558 files, 05:20 to 06:59 UTC | 921.6 | 61.4 |

Total 62.1 core-hours of the 90 ceiling (expected 62). All 20 shard jobs succeeded; no crash, no timeout. Per-file table: `checkpoint-tests-head.tsv`; classification: `checkpoint-classification.tsv`; failing expectations: `checkpoint-failures.txt`.

**Stop rule (record corrected after AUDIT-RELEASE-091).** The frozen rule in `checkpoint-predictions.md` says any file that differs from its prediction is unexpected and stops the work. The classification marked 6 files `unexpected` (the five transcriptomics files and `test-kit305-ruv-failed-run-stops.R`), so the stop rule fired. It was cleared by the audit's ruling, not by my re-reading: the five trx files equal the KIT-285 base and the cause is the request environment variable `MULTISCHOLAR_TRX_MANIFEST_NOTE`, not sva; the kit305 count was pre-declared not firm and it has 0 failed. No rerun is due.

**Result.** 513 files ok, 45 failed. The table has 551 rows equal to their prediction and 7 different: the five trx files, `test-kit305-ruv-failed-run-stops.R` (163/0 against 149/0) and `test-kit286-dia-size-ceiling.R` (68/0, prediction `?`). Of the 45 failing files, 38 equal the KIT-285 base and 7 newly fail since it, all on the expected-to-move lists and with the predicted counts: `test-kit254-omics-correlation-skip`, `test-lipid-12c`, `test-metab-03a`, `test-prot-ruv-factors-in-model`, `test-prot-ruv-levels`, `test-prot-ruv-replicate-structure`, `test-trx-norm-module`. Waiting for the VAL-410 re-record.
- **12 expected-moved files** (KIT-301 six, KIT-303 one, KIT-304 five), each with exactly the predicted counts.
- **5 transcriptomics rows** (`test-module-ci-trx-norm` 63/1, `-trx-da` 52/1, `-trx-summary` 87/1, `test-trx-da-without-ruv` 103/0, `test-kit274-trx-no-ruv-export` 84/0) differ from my prediction (59/2, 48/2, 83/2, 95/2, 72/3) and equal the KIT-285 base exactly. My prediction took the values read by the KIT-301/303/304 runs, which did not set `MULTISCHOLAR_TRX_MANIFEST_NOTE`; the checkpoint, like the KIT-285 one, sets it to 1. That variable, not sva (the checkpoint library had sva 3.60.0), accounts for these five and for the three `same-watch` files below.
- **2 new files with counts different from the prediction**: `test-kit305-ruv-failed-run-stops.R` 163/0 (predicted 149/0, declared not firm) and `test-kit286-dia-size-ceiling.R` 68/0 (predicted `?`).
- **3 `same-watch` files** (`test-kit129-run-path` 711/0, `test-kit224-ruv-feature-levels`, `test-kit220-da-threshold-consumers`): as at the base, not the staging values; same cause (the environment variable).
