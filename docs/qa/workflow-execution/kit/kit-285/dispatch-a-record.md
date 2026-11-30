# KIT-285 dispatch (a): record of distributable run 46384779375

Run on `kit-285` at `e8b6ae902` (fastduckdb pinned at 3f5c4ff0d074a182ff63eb6d2e723ebe95d33c29, the pull-request branch of the Windows port),
`stage=library`, `platform=windows`. Conclusion: success on the first run (development line: 1 of 6). Windows job 08:48:11Z to 08:59:04Z =
10.9 job-minutes = 0.73 core-hours (predicted 17, ceiling 33); the Plan job 10 s. No fix was needed.

## Plan job (the real-runner plan run of the step 6b change)
Succeeded; the guard printed: "no cache, no artifact passed between jobs, no upload from a build job except the guarded parity-results, the encrypted
Windows installer and the journey results" (the five-upload guard unchanged). The changed Windows step (`MSR_INTERNAL: required`) ran and passed.

## The counted Windows checks, against the predictions (dispatch-a-predictions.md): all as predicted
- fastduckdb 0.2.1 loads from the bundle at the pinned commit; fastlimpadpc loads; the 100-column reader check: ok.
- The DIA manifest present and supported: ok, folder `windows_amd64`; `native_query` present (duckdb-c-scope-v1): ok; the writer recorded: ok.
- The DIA precursor rollup admits this build: ok (admitted); the direct Parquet writer admits this build: ok (admitted).
- The DIA_LIMPA route resolves `fastlimpadpc`: ok. The query module's folder: ok, `.Platform$r_arch` is `x64`, folder `libs/x64`.
- The provider `workflow_dia_exact_sum.c` compiled under `-std=c11 -O2 -fPIC -fno-fast-math -Wall -Wextra -Werror` (the gcc lines are in the log); `configure.win`
  produced the Windows manifest (`supported`, `native_query`, `fastduckdb` parts).
- The step's stop conditions (plan guard refusal, precision-guard refusal, unresolved DuckDB name) did not occur. The lifecycle checks of step 5 were not yet in this run.

## What this run does not show
It shows the gate, the manifest and the build admit the Windows route; it has not computed a rollup with the provider on Windows (step 5) or run the lanes (step 7).

## Merge condition (coordinator's ruling, 2026-11-30)
This branch pins a pull-request branch commit of fast_duckdb. Before the port can merge to MultiScholaR's staging, the port must be merged to fast_duckdb's main
(the co-author's review) and the pin moved to that merged commit in DESCRIPTION and `INTERNAL_REMOTES`.
