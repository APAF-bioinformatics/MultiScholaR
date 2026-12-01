# KIT-285 dispatch (b): predictions, written before the dispatch

Dispatch: `distributable.yml`, ref `kit-285`, `stage=library`, `platform=both` (one dispatch: A09), fastduckdb pinned at
`d4e7c4e0b0a467a756287dcb26e266f575f4df14` (the README commit on top of 3f5c4ff0; the `fastduckdb/` tree differs from 3f5c4ff0's by the README only).
Cost: expected Windows 17 job-minutes (dispatch (a) took 10.9 with fewer checks; this adds the two D1 runs and four child runs on a tiny store) and
Linux about 20 (ubuntu-22.04 and 24.04 library jobs; their time is read from the run); expected total about 40 job-minutes = 2.7 core-hours, ceiling
(1.5 x) 60 job-minutes = 4.0 core-hours per run. At most 3 runs, for instrument faults of the new check code only: ceiling 12 core-hours.
This dispatch is also the real-runner plan run of the second guarded workflow change (the memory step, its input and its 55-minute timeout).

## Plan job
Succeeds; the guard line reads "no cache, no artifact passed between jobs, no upload from a build job except the guarded parity-results, the encrypted Windows
installer and the journey results"; the new input `k285_memory` and the step are accepted; the step is skipped (input false).

## Windows: counted lines (each `ok`; the earlier nine of dispatch (a) as before)
- `D1 the provider's sum equals R's sum() bit for bit on every discriminating group`: ok. Lines: groups 50000 x 4; provider min and max 9007199254740994, 9007199254740996, 9007199254740998, 9007199254741000, equal to R's sum() of the same lists.
- `D1 the comparison separates the 53-bit values from the 64-bit ones (it can fail)`: ok.
- `D1 with R's main thread forced to 53 bits and one DuckDB thread ...`: ok. Lines: control word forced 0x037f -> 0x027f (precision bits 2); R sum(c(2^53,1,1)) = 9007199254740992 while forced; the provider's sums unchanged (the guard sets 64 bits inside every callback, which all run on this thread); after the query the main thread's word is back at precision bits 2 (restored to the 53-bit entry state); after the explicit restore R's sum(c(2^53,1,1)) = 9007199254740994.
- `D1 the child R's lines equal this process's`: ok.
- `D1 a perturbed query-module hash is refused with dia_rollup_unavailable`: ok.
- `D2 store_S1`, `D2 store_F1`: ok, with input_sha256 printed (compared with Linux's below).
- `D2 rollup-native_completed`, `D2 rollup-native_no_tmp`, `D2 rollup_native_writer` (writer_backend fast_r): ok.
- `D2 rollup-reference_completed`, `D2 rollup-reference_no_tmp`: ok.
- `D2 rollup_identical`: ok: the native rollup's output pages equal the R reference rollup's, so the provider's sums equal R's sum() on a real store. A difference here is a RESULT against the port, not a fault of the check.
- `D2 filter-physical_completed`, `..._no_tmp`, `D2 filter_writer` (fast_r), `D2 filter-legacy_completed`, `..._no_tmp`, `D2 filter_identical`: ok.
- `D2 comparison_can_fail`: ok.
- On Windows the stores' input_sha256 values: predicted to equal Linux's for S1 and F1 only if the generator's last bits agree (2^x with non-integer x, rnorm, plogis): NOT predicted either way (K285I-04); printed on both platforms and compared by reading, no check depends on it.

## Linux (ubuntu-22.04 and ubuntu-24.04 library jobs): counted lines
- The D1 plain checks: the provider's sums equal R's sum(); the comparison can fail; the child R's lines equal the process's: ok; the lines equal Windows' (the same-commit cross-platform bit comparison on the discriminating groups: expected identical).
- The manifest, rollup, writer (now counted on Linux), engine checks: ok as on staging.
- No forced run, no perturbed-hash check, no D2 (Windows only).

## Stop rules (hand back, no fix)
The provider's sums differ from R's sum() in any group (a result); the guard refuses; the forced run gives 53-bit sums (the guard does not work); the real rollup differs from sum()
(D2 rollup_identical false); a temporary file is left; the child R's lines differ; Linux's D1 fails; the plan guard refuses. A compile error or a script/mechanics fault of the new check code
with no result is an instrument fault (VAL-54): fix and rerun, at most 3 runs.
