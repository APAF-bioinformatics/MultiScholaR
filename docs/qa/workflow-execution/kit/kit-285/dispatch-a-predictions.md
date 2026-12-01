# KIT-285 dispatch (a): predictions, written before the dispatch

Dispatch: `distributable.yml`, ref `kit-285`, `stage=library`, `platform=windows`; fastduckdb pinned at the pull-request branch commit
`3f5c4ff0d074a182ff63eb6d2e723ebe95d33c29` (DESCRIPTION Remotes and `INTERNAL_REMOTES`, the same commit). Development line: up to 6 runs,
about 17 job-minutes each (1.1 core-hours), ceiling 33 (2.2); stop at 13.2 core-hours. This run is also the real-runner plan run of the step 6b
workflow change (the guard in the plan job, and the changed Windows steps).

## What the counted Windows checks must print (check-internal.R, Windows, `dia_required` TRUE)

Each as `ok   <name>[: detail]` (a `FAIL` line fails the job):
- `fastduckdb loads from the bundle` and `fastlimpadpc loads from the bundle`: ok, fastduckdb version 0.2.1.
- `fastduckdb's reader reads back a 100-column Parquet file ...`: ok (100 columns, 500 rows).
- `the DIA manifest: present and supported`: ok, `folder windows_amd64, found` (the platform function returns `windows_amd64` for machine `x86-64`).
- `the DIA manifest: native_query present`: ok, `duckdb-c-scope-v1`.
- `the DIA manifest: the fastduckdb writer recorded`: ok.
- `the DIA precursor rollup admits this build`: ok, `admitted` (the gate admits Windows x86-64 with long double 64; the query manifest, the query module hash under `libs/x64`, the duckdb package files including `duckdb.dll`, and the provider binding all verify).
- `the direct Parquet writer admits this build`: ok, `admitted` (writer capability platform `windows_x86_64`, supported TRUE).
- `the DIA_LIMPA route resolves the fastlimpadpc engine`: ok, `fastlimpadpc`.
- `the query module's folder in fastduckdb (.Platform$r_arch)`: ok, `r_arch 'x64', folder libs/x64`.
The install step: `src/workflow_dia_exact_sum.c` (Windows branch, guard in the wrappers) compiles under `-std=c11 -O2 -fPIC -fno-fast-math -Wall -Wextra -Werror`;
`configure.win` runs `src/build_dia_rsum.R` and writes `inst/duckdb/windows_amd64/manifest.rds` with `supported` TRUE.
Plan job: succeeds, the "No cache and no upload" guard line reads "no cache, no artifact passed between jobs, no upload from a build job except the guarded
parity-results, the encrypted Windows installer and the journey results ...", five uploads in the file.

## Not predictable here / risks (a failure in these is a fault of new code, fixed from the log)
`windows.h` after the earlier probe compiled clean; the `dl*` shim macros, `-Wunused` and `-Werror` in `workflow_dia_exact_sum.c`; the provider's `DUCKDB_STATIC_BUILD`
placement before `duckdb.h`; `configure.win` line endings and `R_ARCH_BIN`; any other install step that assumed Linux-only DIA manifest.

## Stop conditions (no fix, hand back)
The plan guard refuses; the provider's precision guard refuses; a DuckDB name unresolved; a check that passed on staging fails for a reason that is not the new code's compile or gate mechanics.
