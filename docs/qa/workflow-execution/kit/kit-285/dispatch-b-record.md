# KIT-285 dispatch (b): record of distributable run 46389888150

`kit-285` at `19ff28165`, fastduckdb pinned at `d4e7c4e0b0a467a756287dcb26e266f575f4df14`, `stage=library`, `platform=both`. Conclusion: failure (one counted Windows
check). Windows job 09:22:40Z to 09:36:52Z = 14.2 job-minutes; Linux (ubuntu-22.04) 09:22:39Z to 09:36:06Z = 13.5; Plan 8 s: 27.7 job-minutes = 1.85 core-hours
(predicted about 40 and 2.7; ceiling 60 and 4.0). Instrument-fault line: 1 of 3 runs used.

## Plan job (the real-runner plan run of the second guarded workflow change)
Succeeded; the guard line is unchanged: "no cache, no artifact passed between jobs, no upload from a build job except the guarded parity-results, the encrypted Windows installer and
the journey results". The new input and the memory step (55-minute timeout) were accepted; the step was skipped (input false).

## Against the predictions
| Check | Windows | Linux |
|---|---|---|
| D1 provider sum equals R's sum() bit for bit (50,000 groups for each n = 2, 4, 6, 8: 9007199254740994, ...96, ...98, 9007199254741000) | ok, as predicted | ok, as predicted |
| D1 the comparison can fail | ok | ok |
| D1 the child R's lines equal the process's | ok | ok |
| D1 lines equal between Windows and Linux (the same-commit cross-platform bit comparison) | the lines are identical to Linux's | identical |
| D1 a perturbed query-module hash is refused with `dia_rollup_unavailable` | ok | (Windows only) |
| D1 forced 53-bit run (counted) | **FAIL**, see below | (Windows only) |
| D2 stores S1 and F1 generated in a child R (8,960 rows each) | ok | (Windows only) |
| D2 native rollup in a child R: completed, writer `fast_r`, profile P14, no temporary file left | ok | |
| D2 R reference rollup in a child R: completed, no temporary file left | ok | |
| D2 the native rollup's output pages equal the R reference rollup's (R's sum() on the main thread): `623ffe202b1a2df3` both | **ok, identical** | |
| D2 physical sample filter (writer `fast_r`) and legacy filter in child R: completed, no temporary file, identical pages `623ffe202b1a2df3` | ok | |
| the manifest, rollup, writer (now counted), engine checks | ok | ok |

## The failed check: the plant does not survive on the main thread (an instrument fault of the check, not a result against the port)
The forced run set R's main thread to 53 bits (control word 0x037f to 0x027f, read back), then opened the query scope, registered the provider, issued `SET threads = 1`,
and only then computed R's `sum(c(2^53, 1, 1))`: it gave 9007199254740994, the 64-bit value (predicted 9007199254740992). After the provider's query the main thread's word read 0x037f
(predicted 0x027f). So between the plant and the planted `sum()` something in the open, register or SET calls restored 64-bit precision on the calling thread. The provider's
sums were correct (the 64-bit values, as with every unplanted run), but no callback was observed to start at 53 bits, so the guard's set and restore were not shown to do anything. The
production wrapper was not shown wrong either.
This suggests that DuckDB (or the query library) re-establishes the default x87 precision on a thread when it is used, which would also explain why all 8 threads of P1 started at 64 bits
on this runner: a property of the DuckDB build, not of the operating system's thread start. NOT established which call resets it. The (b) stop conditions "the forced run gives 53-bit sums"
and "the guard refuses" did not occur.

## K285I-04: input identity
The Windows S1 store's `input_sha256` is `317fa4ca31bff1afe7afce80ffe39893c45255b2367fdb2960b6a56f96522764`; the Linux M1 value for the same recipe (S1 and F1, seed 283000) is
`de91ee6a79f329b840b0acb2b5058e96ab9aaf664279ef8059b96406c7e2d215`. They differ (the cause is not established: the generator's maths functions, or the serialisation inside the hash),
so cross-platform comparison of the memory-run page hashes at scale is not evaluable (A9 restated); exactness at scale is judged by the in-run sum() check on Windows.
