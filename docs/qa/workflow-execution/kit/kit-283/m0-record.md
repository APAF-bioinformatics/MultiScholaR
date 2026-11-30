# KIT-283 step one: M0 record (run-tests run 46352157357, request kit283-m0-eec7adef, package commit eec7adef)

Read 2026-11-30 from the run's `results` artifact (copies of the small result files are in `m0-results/`). Environment: run-tests R 4.6.1 with the bundle's snapshot library, outside the bundle; Linux 6.8.0-1073-azure, glibc 2.35, 4 vCPU Intel Xeon Platinum 8370C, 16,371,420 kB memory; arrow 25.0.0, duckdb 1.5.5, fastduckdb 0.2.0; native rollup available (environment gate passed). Jobs: plan, scripts and results succeeded; tests and check skipped (as requested). The script exited 0 in 115 s.

## 1. The planted checks (the verdict; `m0-results/checks.txt`)

| Check | Declared expectation (plan.md) | Observed | Result |
|---|---|---|---|
| a, 1 GiB in R's heap | VmHWM above baseline more than 0.9 GiB and R heap peak more than 900 MiB | VmHWM above baseline 1.002 GiB; R heap peak +1,029 MiB; memory.peak 1.349 GiB | PASS |
| a', 1 GiB in a DuckDB table, outside R's heap | VmHWM above baseline more than 0.9 GiB and R heap peak less than 100 MiB | VmHWM above baseline 1.281 GiB; R heap peak +87 MiB; memory.peak 1.607 GiB | PASS |
| b, altered page hash through the report's own rule | untouched pair TRUE/TRUE, altered pair FALSE/FALSE | TRUE/TRUE and FALSE/FALSE | PASS |
| c, planted refusal at the native call | status refused, peak labelled before refusal | refused, class dia_rollup_unavailable, before_refused | PASS |
| c', planted plain failure | status failed, not refused | failed, class simpleError | PASS |
| c'', refusal inside the reference route's write callback | refused, class saved_entity_limit kept, before_refused | refused, class saved_entity_limit, before_refused | PASS |
| d, pairs identical at S1 and S2 | every run equal to its partner | 8 of 8 | PASS |
| e, VmHWM right after the baseline | below 2 GiB | 0.370 GiB in all 10 measured runs | PASS |

**The per-run cgroup scope worked** (`sudo systemd-run --scope`; every row reads "own scope"; the labelled fallback was not used). No instrument defect, no rerun needed.

## 2. Lifecycle figures (S1 = 8,960 rows, S2 = 230,400 rows, F1 = the filter on 8,960 rows after the rollup; two repetitions each, one for F1)

| Run | Rows in | Seconds | Process peak above baseline MiB (VmHWM minus baseline VmRSS) | VmHWM MiB | Baseline VmRSS MiB | R heap peak above baseline MiB | End-of-run RssAnon / RssFile MiB (not at the peak) | Run's cgroup memory.peak MiB (page cache included) | Sample cursor / protein cursor path | Pages equal to partner |
|---|---|---|---|---|---|---|---|---|---|---|
| F1_filter_legacy1 | 8960 | 0.77 | 82 | 461 | 379 | 122 | 363 / 84 | 381 | none_seen / none_seen | TRUE |
| F1_filter_physical1 | 8960 | 1.02 | 87 | 466 | 378 | 122 | 358 / 92 | 381 | none_seen / none_seen | TRUE |
| S1_rollup_native1 | 8960 | 2.15 | 112 | 491 | 379 | 122 | 374 / 94 | 402 | none_seen / none_seen | TRUE |
| S1_rollup_native2 | 8960 | 2.12 | 112 | 490 | 379 | 122 | 374 / 94 | 402 | none_seen / none_seen | TRUE |
| S1_rollup_reference1 | 8960 | 0.79 | 85 | 463 | 379 | 122 | 405 / 58 | 408 | contiguous / cohort | TRUE |
| S1_rollup_reference2 | 8960 | 0.79 | 89 | 467 | 379 | 122 | 409 / 58 | 413 | contiguous / cohort | TRUE |
| S2_rollup_native1 | 230400 | 4.02 | 240 | 618 | 378 | 138 | 450 / 95 | 542 | none_seen / none_seen | TRUE |
| S2_rollup_native2 | 230400 | 4 | 238 | 617 | 379 | 138 | 455 / 95 | 541 | none_seen / none_seen | TRUE |
| S2_rollup_reference1 | 230400 | 5.23 | 292 | 671 | 379 | 204 | 613 / 58 | 649 | contiguous / cohort | TRUE |
| S2_rollup_reference2 | 230400 | 5.16 | 291 | 670 | 379 | 204 | 611 / 58 | 644 | contiguous / cohort | TRUE |

Each line names what it measures: "process peak above baseline" is VmHWM at the end minus the baseline VmRSS (baseline taken after the package loaded and the store opened, with the peak mark reset); "memory.peak" is the run's own cgroup scope counter and includes the baseline and page cache; RssAnon and RssFile are end-of-run values, not the composition at the peak. Reference = `legacy`, native = `P14`. The two repetitions of a route differ by at most 4 MiB in the process peak above baseline (S1) and 1 MiB (S2). F1 rows: sample filter `legacy` then `physical` on the 4,480-row peptide-level store; the two modes' output pages are equal (page hash equal, 1 page), the summary hash is equal, `legacy` writes with the arrow writer and `physical` with the fast writer.

Cursor paths (events): reference rollup on run-major data: sample cursor `contiguous`, protein cursor `cohort`, input not a view; as predicted (plan.md section 5, items 8). The native route and the filter open no cursors of this kind (`none_seen`).

## 3. Overhead and rates measured (for T-1)

- Per measured run, wall seconds minus the operation's seconds: 3.8 to 4.2 s (fresh R process, package load, store open, scope, identity hashing); the copy of the store is outside this figure and was not timed.
- Store generation (`stores.tsv`): S1 3.9 s, S2 9.6 s (about 25 microseconds per row above a fixed 3.7 s); F1 (the same size plus the native rollup in process) 6.6 s.
- Operation rates, S1 to S2 difference: reference about 20 microseconds per row (KIT-008: 17), native about 8.4 microseconds per row plus about 2.1 s fixed (KIT-008: 6.7). Reference/native seconds at S2: 5.2 / 4.0 (ratio 1.3, not the 2.6 of KIT-008's 960,000 rows: the native fixed cost dominates at this size).
- Bytes per row of the largest sample group (`object.size`): 271 (S2), inside the 258 to 276 predicted.
- Job time: the scripts job ran 04:16:26 to 04:29:36 (13.2 min), of which the library install before the driver started was about 11.2 min (driver start 04:27:40) and the driver 1.9 min. The whole run (plan 0.3 min, scripts 13.2, results 0.5) is about 14.0 job-minutes, about 0.93 core-hours at 4 cores (the ticket expected M0 at 28 minutes, 1.87).

## 4. Unpredicted

- The fixed library install (11.2 min) is the larger part of a run-tests job; every extra job pays it. This changed the M1 arithmetic (plan.md section 6).
- At S2 the reference rollup's process peak above baseline (292 MiB) is higher than the native's (240 MiB), by far more than the spread (1 MiB); its R heap peak is higher too (204 against 138 MiB). The conditional-journey rule reads S3 and S5, not S2.
- The R heap peak above baseline is 121.7 MiB in every S1 run and in both filter runs, identical to the digit: a floor of the instrument at small sizes (likely the gc max-used mark set while tracing or loading), not a property of the routes. Read the R heap column only where it exceeds this floor.
- The fast-writer `physical` filter mode and the arrow `legacy` mode gave identical output pages at F1 (a prediction of 50/50).
- 1 GiB held in DuckDB raised VmHWM by 1.281 GiB (DuckDB working space above the data).
