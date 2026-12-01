# KIT-285: the three prepared requests (written, none sent; the coordinator sends them)

## 1. Linux regression, step 7a (run-tests; S-5 at scale)
Request: `requests/kit285-linux-regression.json` (run-tests, ubuntu-22.04, reference BLAS; `package_commit` is set at send to the kit-285 head). Script `packaging/verify/k285-memory/regress.R`: regenerates S3 and S5 (native rollup, backend P14) and F3 and F5
(physical sample filter) with the same generator recipes as M1, twice each, and prints `K285R` lines.
- **Before-values:** `m1-before-values.json` (M1 at eec7adef: page hash and summary hash per store, input hash per store; every repetition gave one value).
- **How evaluability is decided on Linux:** for each store the regenerated `input_sha256` is compared with M1's FIRST. Equal: the page hash and summary hash are compared and any difference is a change by the port (S-5; build-bound identity strings are not compared).
  Different: that store is reported NOT EVALUABLE and no output comparison is made (no fallback). On Linux the generator, the platform and the R version are M1's, so equality is expected (predicted: equal for all four stores); the
  Windows stores differ from M1's already at S1 (run 46389888150), the reason not established.
- **Predictions:** four stores EQUAL inputs; eight runs print `IDENTICAL to M1's`; writer `fast_r` for the rollup and the physical filter; final line "regression: no difference where the inputs were identical"; exit 0.
- **Cost:** expected 2.0 core-hours (about 30 job-minutes: store generation 17 + 16 + 65 + 80 s, eight runs of 10 to 35 s, set-up), ceiling 3.0 (45 minutes; the script timeout is 45).
- **Stop:** any DIFFERENT, any missing result, an unevaluable store (report, do not fall back).

## 2. (e) the Windows memory run (distributable, opt-in step)
Dispatch: `gh workflow run distributable.yml --ref kit-285 -f stage=library -f platform=windows -f k285_memory=true`, after (b) is green and the audit's word.
- **What it runs:** the library stage (about 14 job-minutes), then the step `k285memory` (`packaging/verify/k285-memory/driver.R`, 55-minute timeout): the instrument's planted checks first (a, a', c, c', b, e), the stores S1, S3, S5, D4, D5 (native rollup, 2 or 3 reps) and F3, F5 (physical filter, 3 reps), a fresh R process per run, log lines `K285M ...`; nothing uploaded.
- **Cost:** expected 45 job-minutes = 3.0 core-hours; ceiling 68 = 4.5 per run; one run plus one correction (9.0).
- **Predictions (Windows, K285M lines):**
  - instrument: CHECK a and a' PASS (a 1 GiB plant is seen by the peak working set; the DuckDB plant by the working set and not by gc()), c, c', b, e PASS; the ps field names `wset`, `peak_wset`, `pagefile`, `peak_pagefile` exist.
  - every run completes (status completed), no `tmp_left`, the page hashes identical across repetitions of a store, the in-run sum() check "200 groups ... 0 raw and 0 normalised mismatches" (or "unavailable" with the reason if my column-name guesses are wrong: a defect of the check, not a result).
  - peak working set above baseline within a factor of 2 of Linux's M1 figures (native rollup: S1 0.11, S3 0.31, S5 1.3 to 1.4, D4 0.8, D5 1.2 to 1.3 GiB; physical filter F3 0.16, F5 0.22 to 0.24), peak commit lower than the working set; some peaks flagged `hidden` at S1 and the filters. No threshold is set; the owner judges.
  - the Windows `input_sha256` values differ from M1's (printed beside; A9 not evaluable then).
- **Stop:** an instrument check FAIL (no measurement taken, the driver stops); an INSTRUMENT FAILURE from the environment gate; a refusal or failure at any size (a result, recorded with its peak).

## 3. (d) the stage-full dispatch on both platforms
Dispatch: `gh workflow run distributable.yml --ref kit-285 -f stage=full -f platform=both`, after the co-author's review of fast_duckdb pull request #1 (the tree-identity rule of outcome.md) and the audit's word.
- **What it runs:** the Linux jobs (ubuntu-22.04 with all lanes, ubuntu-24.04 with the GUI-entry lanes and the lifecycle) and the Windows job with the DIA lanes added (GUI-entry `prot_dia`, `prot_dia_limpa` and the e2e `proteomics-dia`, `proteomics-dia-limpa`, `proteomics-enrichment`), the lifecycle, the figure paths and the journey steps as for `full`.
- **Cost:** expected 264 job-minutes (Windows 147 + Linux 117) = 17.6 core-hours; ceiling 396 = 26.4 per run; one run plus one correction.
- **Predictions:**
  - Windows: the DIA lanes complete every step; the e2e lanes pass 42, 86 and 98 expectations; the DPC engine recorded is `fastlimpadpc`; the execution record's writer is `fast_r`; `FPRINT ... LEAF` lines printed for `prot_dia` and `prot_dia_limpa`.
  - Linux: e2e lanes 42, 86, 98; the GUI-entry DIA lanes' differences from their stored oracles no larger than in run 45608074480 (`prot_dia` 24 discrete differences in 4 steps, `prot_dia_limpa` 6 digest differences, to be re-read).
  - Comparison (`packaging/verify/compare-platforms.py` on the two jobs' lines, run by the coordinator): leaves agree exactly or inside 1e-6 relative / 1e-9 absolute; discrete leaves identical; the rollup digests identical (the sum is exact on both); differences are reported with leaf, size and inferred cause, never widened. The e2e DIA lanes are compared by pass counts only (the stated limit).
- **Stop (S-4):** any discrete difference between Windows and Linux or a bit difference in a rollup digest: one cause analysis, one repair, one rerun.
