# KIT-283 W0: the Windows survey (distributable run 46352131718, branch kit-283 at e7ee8ad5, stage library, platform windows)

Read 2026-11-30 from the job log; the lines are the "note W0" notes printed by the Windows branch of `packaging/verify/check-internal.R` (counts = FALSE, so they cannot fail the check). Jobs: plan and the Windows job (windows-2025, 04:16:02 to 04:32:55, 16.9 min) succeeded; the Linux and the other jobs were skipped. The check ended "KIT-134 CHECK PASSED: the internal packages in the bundle".

| Note | Value on the Windows runner |
|---|---|
| machine, long double digits | `x86-64`, 64 (an 80-bit long double exists; note the machine string is `x86-64`, not `x86_64`) |
| cpu | AMD64 Family 25 Model 1 Stepping 1, AuthenticAMD |
| `fastduckdb::parquet_writer_capabilities()` | api `incremental-parquet-v2`, input_modes `r_columns`, **platform `linux_x86_64`, supported FALSE**, max_batch_rows 10,000, max_batch_bytes 67,108,864, max_threads 8, built with rustc 1.99.1 / cargo 1.99.1 (locked), r_version `R version 4.6.1 (2026-06-24 ucrt)` (the full line is in the run log) |
| `diaRollupNativeInfo()` | refused, class `dia_rollup_unavailable`: "native DIA rollup requires Linux x86_64 with 80-bit long double" |
| `workflowFastWriterInfo()` | refused, class `saved_entity_unsupported`: "direct writer requires the qualified incremental fastduckdb build" |
| DIA manifest present (`inst/duckdb/linux_amd64/manifest.rds`) | FALSE |

What the Windows machine has and lacks for the two blocked steps (facts; the choice is OD-6, not made here):
- **Step 4, the precursor rollup:** the reference route (arrow reader and writer) needs none of the above; the native route is refused at its first gate (the platform check, and the manifest is absent).
- **Step 6, the sample filter:** the default `physical` mode needs the fast writer: its capability record reports `supported FALSE` with platform `linux_x86_64`, and `workflowFastWriterInfo()` is refused. So on this build `physical` cannot run on Windows; the arrow-writer `legacy` mode has no such requirement (ticket 5.4, second branch). At F1 on Linux the two modes gave equal output pages (m0-record.md).
- The instrument saw the expected refusal (the planted-check equivalent for W0), so the lines are real survey results.

Cost: Windows job 16.9 min plus plan 0.1 min, about 1.13 core-hours at 4 cores (ticket expected 1.47).
