# KIT-285 step 8: the Windows memory table, first complete send: run 46402861655

`kit-285` at `79d83f5c`, pin `d4e7c4e0`, windows-2025 (AMD EPYC family 25 model 1, 4 cores, 16.0 GiB physical memory), R 4.6.1, duckdb 1.5.5, fastduckdb 0.2.1. The library stage plus the memory step: Windows job 10:45:02Z to 11:22:15Z = 37.2 job-minutes = 2.5 core-hours
(expected 3.0, ceiling 4.5). Synthetic stores only; one step per fresh R process; a fresh copy of the store for every run; the stores generated in separate processes; no threshold is set (the owner judges).
The peak counters are `ps::ps_memory_info()`'s peak working set and peak commit; "above baseline" is the peak minus the current working set (commit) after loading the package and opening the store (0.405 to 0.407 GiB working set, 0.423 to 0.424 GiB commit).

## The instrument (its planted checks, run first): all PASS
a (1 GiB in R's heap): peak working set +0.972 GiB, R heap +1,030 MiB; a' (1 GiB in DuckDB): +1.344 GiB, R heap +92 MiB; c (planted refusal recorded as refused, peak labelled before refusal); c' (planted failure recorded as failed); b (an altered page hash breaks the identity rule); e (baseline peak 0.407 GiB).

## Table (GiB; seconds)
| store | operation | rep | seconds | peak working set above baseline | peak working set absolute | peak commit above baseline | peak commit absolute |
|---|---|---|---|---|---|---|---|
| S1 | rollup native | 1 | 2.0 | 0.075 | 0.482 | 0.085 | 0.509 |
| S1 | rollup native | 2 | 2.0 | 0.073 | 0.480 | 0.085 | 0.509 |
| S3 | rollup native | 1 | 6.2 | 0.208 | 0.614 | 0.215 | 0.637 |
| S3 | rollup native | 2 | 6.3 | 0.205 | 0.611 | 0.216 | 0.640 |
| S3 | rollup native | 3 | 6.2 | 0.201 | 0.607 | 0.213 | 0.636 |
| S5 | rollup native | 1 | 30.1 | 1.185 | 1.592 | 1.289 | 1.714 |
| S5 | rollup native | 2 | 29.9 | 1.240 | 1.647 | 1.355 | 1.779 |
| S5 | rollup native | 3 | 30.0 | 1.201 | 1.607 | 1.336 | 1.759 |
| D4 | rollup native | 1 | 20.8 | 0.701 | 1.108 | 0.851 | 1.274 |
| D4 | rollup native | 2 | 21.9 | 0.700 | 1.108 | 0.865 | 1.290 |
| D4 | rollup native | 3 | 21.9 | 0.701 | 1.108 | 0.867 | 1.290 |
| D5 | rollup native | 1 | 36.3 | 1.016 | 1.424 | 1.247 | 1.672 |
| D5 | rollup native | 2 | 35.8 | 1.040 | 1.447 | 1.191 | 1.615 |
| D5 | rollup native | 3 | 36.3 | 0.972 | 1.378 | 1.204 | 1.627 |
| F3 | filter physical | 1 | 2.5 | 0.108 | 0.514 | 0.093 | 0.517 |
| F3 | filter physical | 2 | 2.5 | 0.108 | 0.513 | 0.092 | 0.515 |
| F3 | filter physical | 3 | 2.5 | 0.105 | 0.512 | 0.089 | 0.514 |
| F5 | filter physical | 1 | 13.5 | 0.176 | 0.583 | 0.161 | 0.586 |
| F5 | filter physical | 2 | 13.7 | 0.170 | 0.575 | 0.154 | 0.577 |
| F5 | filter physical | 3 | 13.8 | 0.191 | 0.583 | 0.174 | 0.583 |
Linux M1 figures beside them (peak of the process above its baseline, VmHWM-based, native rollup / physical filter, at eec7adef, same recipes): S1 0.110 to 0.112; S3 0.309 to 0.317; S5 1.323 to 1.428; D4 0.795 to 0.826; D5 1.217 to 1.302; F3 0.153 to 0.159; F5 0.215 to 0.241.
Windows working set above baseline: S1 0.073 to 0.075, S3 0.201 to 0.208, S5 1.185 to 1.240, D4 0.700 to 0.701, D5 0.972 to 1.040, F3 0.105 to 0.108, F5 0.170 to 0.191: below Linux's at every case (S5 and D5 within about 15 and 20 percent, D4 15 percent below, the small ones and the filters about a third below).
(The counters differ: working set includes mapped file pages; commit is higher than the working set in the rollups, up to 1.36 GiB at S5, 1.25 GiB at D5.) No case was refused or failed, none hid its peak behind the load-time peak, no temporary file was left (all rows), the page hashes were identical across repetitions of each store.

## Input hashes beside M1's (K285I-04)
Windows `input_sha256`: S1 `317fa4ca...` (M1 `de91ee6a...`), S3 `eb1a2012...` (M1 `f68904df...`), S5 `f6d81db0...` (M1 `b82bb317...`), F3 = S3's, F5 = S5's; D4 `5bfb7724...`, D5 `d84881bd...` (no M1 value read for D4 and D5). They all differ where M1 has a value:
the Windows stores are not M1's stores (cause not established: the generator's maths functions or the serialisation inside the hash). The comparison of Windows page hashes with M1's is therefore not evaluable (A9 as restated; no fallback).
The Windows S3 and S5 summary hashes (`1cdc6229...` and `d1d69f32...`) and the F3 and F5 summary hashes (`6d930ce6...`, `a3c79ea4...`) EQUAL M1's although the page hashes differ (738e511c... against 0ca98a85...; f7b1221b... against 90257799...): the summary (counts and flags) does not depend on the last bits; the pages do.

## The in-run sum() check: an instrument defect, found by reading, not a result against the port
The rollup rows printed "200 groups of the first run recomputed with sum(): 9 to 16 raw and normalised mismatches" (S1 16, S3 14, S5 15, D4 9, D5 14). The check recomputed each group with `sum()` over all rows including missing quantities; the generator makes 2 to 12 percent of the
quantities missing (`helper-workflow-checkpoint-fixtures.R:155-157`) and the rollup sums the observed precursors only, so `sum()` without `na.rm` gave a missing value where the rollup gave a number: the mismatch fractions (4.5 to 8 percent) match the missingness. Independent evidence on a real route: D2's native
rollup output pages equal the R reference rollup's on Windows. The check is corrected (observed values only; none observed gives a missing value) and its line is carried into the run table; this table stands, the corrected check is re-sent once (`dispatch-b5-predictions.md`: 0 mismatches expected;
any mismatch with the corrected check is a result).
