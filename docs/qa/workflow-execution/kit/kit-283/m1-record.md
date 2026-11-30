# KIT-283 step one: M1 record (three run-tests runs at package commit eec7adef, requests `-t2`)

For the owner. **No threshold is set here and no judgement of "spike" is made; the owner judges from the numbers.** Read 2026-11-30 from the runs' `results` artifacts (copies of the small result files are in `m1-results/{sizes,depth,filter}/`).

## 1. The runs, in order

| Run | Request | Exit / conclusion | Rows measured | Outcome | Scope | Scripts job |
|---|---|---|---|---|---|---|
| `m1-sizes` 46360720139 | kit283-m1-sizes | script exit 0 (1,429 s); success | 36 | 36 completed; pages of reference and native identical at every size | every run "own scope" | 05:36:54 to 06:11:36 (34.7 min) |
| `m1-depth` 46360713960 | kit283-m1-depth | script exit 0 (1,320 s); success | 28 | 26 completed; **2 refused** (D5 reference, both repetitions: class `saved_entity_limit`, message "scientific group exceeds 64 MiB"); identical pages at every size where both completed | every run "own scope" | 05:36:52 to 06:10:09 (33.3 min) |
| `m1-filter` 46360717274 | kit283-m1-filter | script exit 0 (259 s); success | 12 | 12 completed, none refused, failed or skipped; pages of `legacy` and `physical` identical (23 pages at S3, 293 at S5) | every run "own scope" | 05:36:51 to 05:50:42 (13.9 min) |

**Why the filter job took 14 minutes, not about 43.** It is not a failure: all 12 rows ran. The 43-minute script expectation came from deliberately conservative factors (generation twice the measured rate above 230,400 rows, filter 50 microseconds per row). Measured: the rolled stores took 17.8 s (F3) and 80.1 s (F5) to build, and the filter ran in 1.8 to 2.1 s (F3) and 10.0 to 11.6 s (F5), about 3.5 to 4 microseconds per rolled row. The plan's derived figures were an over-estimate for this job; nothing was skipped.

No environment refusal, no timeout, no row without a figure, no instrument event. The environment is the same in all three runs (R 4.6.1 with the bundle's snapshot library, outside the bundle; Linux 6.8.0-1073-azure; 4 vCPU; 16 GB, 3 GiB swap; glibc 2.35; arrow 25.0.0; duckdb 1.5.5); **the CPU model differs between jobs**: `m1-sizes` and `m1-filter` ran on an Intel Xeon Platinum 8573C, `m1-depth` on a Xeon Platinum 8370C. S4 appears in both `m1-sizes` and `m1-depth` and agrees: reference 0.487 to 0.496 and 0.492 to 0.498 GiB above baseline, native 0.470 to 0.481 and 0.464 to 0.495 GiB.

## 2. What each figure measures

- **Process peak above baseline**: VmHWM at the end of the run minus the baseline VmRSS (0.369 to 0.370 GiB in every run: the package loaded and the store opened, the kernel peak mark reset after a full garbage collection). The lead figure.
- **VmHWM**: the absolute process high-water mark (baseline plus the above). Includes file-backed pages; does not include swapped-out pages (the runner has 3 GiB swap; with at most 1.8 GiB reached and about 14.8 GB available it is not expected to be used, but swap was not measured).
- **memory.peak**: the peak of the run's own cgroup scope: includes the baseline and the page cache, but not shared library pages first faulted by another cgroup; a cross-check, not the lead figure. Minus the absolute VmHWM it ranges from -0.086 GiB (S1 native) to +0.259 GiB (O2 reference), and +0.18 to +0.21 GiB at D4, D5 and S5 native; this is consistent with its declared content (page cache, charged to the scope for the tables a run writes), not an instrument fault.
- **R heap peak above baseline**: `gc()` "max used" minus the baseline heap in use. It has a fixed first-use floor of about 0.119 GiB (121.7 MiB) in a fresh process, the same on both routes (seen at S1 in M0); read route differences, not small absolutes. It does not see arrow or DuckDB memory: the native route's R heap is flat (0.135 to 0.178 GiB at every size) while its process peak reaches 1.4 GiB.
- **Refused rows**: the peak is the one reached BEFORE the refusal (its own columns in `results.tsv`: `peak_before_stop_gib`, `vmhwm_before_stop_gib`); it is not a route figure and has no ratio.
- Not in the tables: end-of-run RssAnon and RssFile (end-of-run values, not the composition at the peak; they are in `results.tsv`). `sample_cursor_view_null` is read only where a sample cursor ran (reference rows): it is TRUE there (input not a view); on the native and filter rows "none_seen" means no cursor of this kind ran, not "the input is not a view".

**Unit of every rows-per-sample figure in this record: precursor rows per sample, after the Q-value and protein-peptide filters (precursor rows entering the rollup).**

## 3. The figures (every measured store and route; GiB unless stated; min to max over the repetitions)

Reference = `legacy` (R reference route, `computeDIAReferencePrecursorRollup(..., "legacy")`); native = `P14`. Repetitions: 3 at S3 and S5 (counterbalanced R N | N R | R N), 2 elsewhere. "Rows in / out" are precursor rows in and peptide rows out (for the filter rows the stored input is the peptide-level table of the rollup output: 226,992 rows at F3, 2,923,200 at F5; all samples kept, cutoff 1).

| Job | Store | Route | Reps | Status | Rows in / out | Rows per sample (precursor rows per sample, after the Q-value and protein-peptide filters) | Bytes per row | Baseline VmRSS GiB | Process peak above baseline GiB (VmHWM minus baseline) | VmHWM GiB | memory.peak GiB (own scope) | R heap peak above baseline GiB | Seconds | Sample / protein cursor |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| sizes | S1 | rollup reference | 2 | completed | 8960 / 4480 | 1120 | 273 | 0.370 | 0.084 to 0.086 | 0.454 to 0.456 | 0.401 to 0.402 | 0.119 | 0.8 to 0.9 | contiguous / cohort |
| sizes | S1 | rollup native | 2 | completed | 8960 / 4480 | 1120 | 273 | 0.370 to 0.370 | 0.110 to 0.112 | 0.480 to 0.481 | 0.394 to 0.395 | 0.119 | 2.1 to 2.2 | none_seen / none_seen |
| sizes | S2 | rollup reference | 2 | completed | 230400 / 115200 | 19200 | 271 | 0.370 to 0.370 | 0.267 to 0.277 | 0.636 to 0.647 | 0.617 to 0.625 | 0.200 | 5.4 to 5.5 | contiguous / cohort |
| sizes | S2 | rollup native | 2 | completed | 230400 / 115200 | 19200 | 271 | 0.369 to 0.370 | 0.247 to 0.247 | 0.617 to 0.617 | 0.543 to 0.543 | 0.135 | 4.1 to 4.2 | none_seen / none_seen |
| sizes | S3 | rollup reference | 3 | completed | 453984 / 226992 | 37832 | 271 | 0.370 to 0.370 | 0.327 to 0.352 | 0.697 to 0.721 | 0.673 to 0.705 | 0.226 | 10.4 to 10.8 | contiguous / cohort |
| sizes | S3 | rollup native | 3 | completed | 453984 / 226992 | 37832 | 271 | 0.370 to 0.370 | 0.309 to 0.317 | 0.678 to 0.687 | 0.616 to 0.625 | 0.154 | 7.1 to 7.2 | none_seen / none_seen |
| sizes | S4 | rollup reference | 2 | completed | 960000 / 480000 | 80000 | 264 | 0.370 to 0.370 | 0.487 to 0.496 | 0.857 to 0.866 | 0.872 to 0.882 | 0.322 | 20.6 to 20.9 | contiguous / cohort |
| sizes | S4 | rollup native | 2 | completed | 960000 / 480000 | 80000 | 264 | 0.370 to 0.370 | 0.470 to 0.481 | 0.839 to 0.850 | 0.808 to 0.819 | 0.136 | 9.6 to 9.6 | none_seen / none_seen |
| sizes | S5 | rollup reference | 3 | completed | 5846400 / 2923200 | 19488 | 271 | 0.369 to 0.370 | 0.919 to 0.926 | 1.288 to 1.296 | 1.477 to 1.489 | 0.729 to 0.729 | 109.5 to 111.2 | contiguous / cohort |
| sizes | S5 | rollup native | 3 | completed | 5846400 / 2923200 | 19488 | 271 | 0.370 to 0.370 | 1.323 to 1.428 | 1.693 to 1.798 | 1.871 to 1.992 | 0.176 | 30.9 to 31.8 | none_seen / none_seen |
| sizes | O2 | rollup reference | 2 | completed | 5846400 / 2923200 | 19488 | 275 | 0.370 to 0.370 | 1.136 to 1.196 | 1.506 to 1.565 | 1.765 to 1.824 | 0.699 to 0.699 | 110.6 to 112.9 | cohort / contiguous |
| sizes | O2 | rollup native | 2 | completed | 5846400 / 2923200 | 19488 | 275 | 0.370 to 0.370 | 1.327 to 1.337 | 1.697 to 1.706 | 1.836 to 1.846 | 0.176 | 31.7 to 31.8 | none_seen / none_seen |
| sizes | E1 | rollup reference | 2 | completed | 960000 / 480000 | 80000 | 257 | 0.370 to 0.370 | 0.512 to 0.512 | 0.881 to 0.882 | 0.906 to 0.909 | 0.331 | 20.0 to 20.9 | contiguous / cohort |
| sizes | E1 | rollup native | 2 | completed | 960000 / 480000 | 80000 | 257 | 0.370 to 0.370 | 0.464 to 0.472 | 0.834 to 0.842 | 0.801 to 0.809 | 0.154 | 8.2 to 8.3 | none_seen / none_seen |
| sizes | E2 | rollup reference | 2 | completed | 960000 / 480000 | 4800 | 277 | 0.370 to 0.370 | 0.475 to 0.486 | 0.845 to 0.855 | 0.865 to 0.874 | 0.323 | 18.2 to 19.3 | contiguous / cohort |
| sizes | E2 | rollup native | 2 | completed | 960000 / 480000 | 4800 | 277 | 0.370 to 0.370 | 0.437 to 0.471 | 0.807 to 0.840 | 0.765 to 0.799 | 0.154 | 8.0 to 8.0 | none_seen / none_seen |
| depth | D1 | rollup reference | 2 | completed | 240000 / 120000 | 20000 | 286 | 0.370 to 0.370 | 0.366 to 0.367 | 0.735 to 0.736 | 0.707 to 0.710 | 0.292 | 5.7 to 5.7 | contiguous / cohort |
| depth | D1 | rollup native | 2 | completed | 240000 / 120000 | 20000 | 286 | 0.370 to 0.370 | 0.257 to 0.265 | 0.627 to 0.635 | 0.554 to 0.562 | 0.135 | 5.1 | none_seen / none_seen |
| depth | S4 | rollup reference | 2 | completed | 960000 / 480000 | 80000 | 264 | 0.370 to 0.370 | 0.492 to 0.498 | 0.862 to 0.868 | 0.884 to 0.899 | 0.322 | 19.9 to 20.2 | contiguous / cohort |
| depth | S4 | rollup native | 2 | completed | 960000 / 480000 | 80000 | 264 | 0.370 to 0.370 | 0.464 to 0.495 | 0.834 to 0.865 | 0.805 to 0.836 | 0.136 | 9.2 to 9.3 | none_seen / none_seen |
| depth | D3 | rollup reference | 2 | completed | 1920000 / 960000 | 160000 | 260 | 0.370 to 0.370 | 0.704 to 0.708 | 1.074 to 1.078 | 1.182 to 1.191 | 0.398 | 43.9 to 44.8 | contiguous / cohort |
| depth | D3 | rollup native | 2 | completed | 1920000 / 960000 | 160000 | 260 | 0.370 to 0.370 | 0.657 to 0.666 | 1.027 to 1.035 | 1.062 to 1.069 | 0.154 | 15.6 to 15.7 | none_seen / none_seen |
| depth | D4 | rollup reference | 2 | completed | 3000000 / 1500000 | 250000 | 258 | 0.370 to 0.370 | 0.912 to 0.914 | 1.282 to 1.284 | 1.466 to 1.466 | 0.632 | 74.8 to 75.4 | contiguous / cohort |
| depth | D4 | rollup native | 2 | completed | 3000000 / 1500000 | 250000 | 258 | 0.370 to 0.370 | 0.795 to 0.826 | 1.165 to 1.196 | 1.257 to 1.288 | 0.154 | 23.7 to 23.9 | none_seen / none_seen |
| depth | D4p | rollup reference | 2 | completed | 3000000 / 1500000 | 250000 | 262 | 0.369 to 0.370 | 1.043 to 1.044 | 1.412 to 1.414 | 1.558 to 1.559 | 0.835 | 68.1 to 70.4 | cohort / contiguous |
| depth | D4p | rollup native | 2 | completed | 3000000 / 1500000 | 250000 | 262 | 0.370 to 0.370 | 0.775 to 0.816 | 1.144 to 1.186 | 1.185 to 1.234 | 0.154 | 23.0 to 23.9 | none_seen / none_seen |
| depth | D5 | rollup reference | 2 | refused (peak BEFORE refusal) | 4800000 / - | 400000 | 258 | 0.370 to 0.370 | 0.810 to 0.825 | 1.179 to 1.194 | 1.391 to 1.395 | 0.619 | 42.0 to 42.4 | contiguous / cohort |
| depth | D5 | rollup native | 2 | completed | 4800000 / 2400000 | 400000 | 258 | 0.370 to 0.370 | 1.217 to 1.302 | 1.587 to 1.672 | 1.796 to 1.889 | 0.176 | 39.3 to 39.5 | none_seen / none_seen |
| depth | W3 | rollup reference | 2 | completed | 1920000 / 960000 | 160000 | 277 | 0.370 to 0.370 | 0.761 to 0.768 | 1.130 to 1.137 | 1.244 to 1.252 | 0.401 | 45.1 to 45.8 | contiguous / cohort |
| depth | W3 | rollup native | 2 | completed | 1920000 / 960000 | 160000 | 277 | 0.370 to 0.370 | 0.833 to 0.837 | 1.203 to 1.207 | 1.250 to 1.254 | 0.178 | 16.2 to 16.3 | none_seen / none_seen |
| filter | F3 | filter legacy | 3 | completed | 453984 / 226992 | 37832 | 271 | 0.370 to 0.370 | 0.219 to 0.224 | 0.588 to 0.594 | 0.522 to 0.534 | 0.135 | 1.8 to 1.8 | none_seen / none_seen |
| filter | F3 | filter physical | 3 | completed | 453984 / 226992 | 37832 | 271 | 0.370 to 0.370 | 0.153 to 0.159 | 0.523 to 0.528 | 0.452 to 0.456 | 0.143 | 2.1 to 2.1 | none_seen / none_seen |
| filter | F5 | filter legacy | 3 | completed | 5846400 / 2923200 | 19488 | 271 | 0.370 to 0.370 | 0.412 to 0.449 | 0.782 to 0.819 | 0.889 to 0.912 | 0.181 | 11.3 to 11.6 | none_seen / none_seen |
| filter | F5 | filter physical | 3 | completed | 5846400 / 2923200 | 19488 | 271 | 0.370 to 0.370 | 0.215 to 0.241 | 0.585 to 0.611 | 0.649 to 0.672 | 0.176 | 10.0 to 10.1 | none_seen / none_seen |

**Reading the spread.** Repetitions of one route differ by at most 0.025 GiB (S3 reference), 0.105 GiB (S5 native), 0.084 GiB (D5 native) in the process peak above baseline; a difference smaller than these is not resolved. The reference minimum exceeds the native maximum (resolved) at S2, S3, E1, E2, D1, D3, D4 and D4p (for example D4: 0.912 against 0.826; D4p: 1.043 against 0.816); the only unresolved pair is S4 in `m1-depth` (reference 0.492 to 0.498 against native 0.464 to 0.495), and S4 in `m1-sizes` is resolved only by 0.006 GiB (0.487 against 0.481). The native minimum exceeds the reference maximum (resolved) at S1, S5, O2 and W3 (S5: 1.323 against 0.926; W3: 0.833 against 0.768 GiB).

**Ratios (reference / native), beside the absolute figures above:**

| Job | Store | Reference / native: process peak above baseline (ratio of means) | Reference / native: seconds | Reference max vs native max (peak above baseline, GiB) |
|---|---|---|---|---|
| sizes | S1 | 0.77 | 0.38 | 0.086 vs 0.112 (native above) |
| sizes | S2 | 1.10 | 1.32 | 0.277 vs 0.247 (reference above) |
| sizes | S3 | 1.07 | 1.47 | 0.352 vs 0.317 (reference above) |
| sizes | S4 | 1.03 | 2.16 | 0.496 vs 0.481 (reference above) |
| sizes | S5 | 0.67 | 3.51 | 0.926 vs 1.428 (native above) |
| sizes | O2 | 0.88 | 3.52 | 1.196 vs 1.337 (native above) |
| sizes | E1 | 1.09 | 2.48 | 0.512 vs 0.472 (reference above) |
| sizes | E2 | 1.06 | 2.34 | 0.486 vs 0.471 (reference above) |
| depth | D1 | 1.40 | 1.12 | 0.367 vs 0.265 (reference above) |
| depth | S4 | 1.03 | 2.16 | 0.498 vs 0.495 (reference above) |
| depth | D3 | 1.07 | 2.83 | 0.708 vs 0.666 (reference above) |
| depth | D4 | 1.13 | 3.15 | 0.914 vs 0.826 (reference above) |
| depth | D4p | 1.31 | 2.95 | 1.044 vs 0.816 (reference above) |
| depth | W3 | 0.91 | 2.80 | 0.768 vs 0.837 (native above) |

## 4. The depth series, and where the reference route refuses

Unit: precursor rows per sample, after the Q-value and protein-peptide filters.

Depth is varied at 12 samples and 5,000 proteins by rows per protein and sample (generator strings, run-major unless marked). Reference route:

| Store | Rows per sample (precursor rows per sample, after the Q-value and protein-peptide filters) | Bytes per row (`object.size`, largest group) | Derived boundary = 64 MiB / bytes per row | Outcome | Process peak above baseline (peak before refusal for D5) | VmHWM | memory.peak |
|---|---|---|---|---|---|---|---|
| D1 | 20,000 | 286 | 234,548 | completed | 0.366 to 0.367 | 0.735 to 0.736 | 0.707 to 0.710 |
| S4 (= D2) | 80,000 | 264 | 254,654 | completed | 0.492 to 0.498 (`m1-depth`) | 0.862 to 0.868 | 0.884 to 0.899 |
| D3 | 160,000 | 260 | 258,344 | completed | 0.704 to 0.708 | 1.074 to 1.078 | 1.182 to 1.191 |
| D4 (run-major) | 250,000 | 258 | 259,700 | completed | 0.912 to 0.914 | 1.282 to 1.284 | 1.466 |
| D4p (protein-major) | 250,000 | 262 | 255,741 | completed | 1.043 to 1.044 | 1.412 to 1.414 | 1.558 to 1.559 |
| W3 (DIA-NN-format strings) | 160,000 | 277 | 242,257 | completed | 0.761 to 0.768 | 1.130 to 1.137 | 1.244 to 1.252 |
| D5 | 400,000 | 258 | 260,611 | **refused**, class `saved_entity_limit` (> rlang_error > error > condition), message "scientific group exceeds 64 MiB" (both repetitions) | **0.810 to 0.825 before the refusal** | 1.179 to 1.194 before the refusal | 1.391 to 1.395 |

- **Measured interval (deepest completed to shallowest refused): between 250,000 and 400,000 rows per sample** for the generator's strings. The **derived boundary** beside it (64 MiB divided by the measured bytes per row; INFERRED as the delivered group's size, which also carries a source-order attribute) is about 259,700 rows per sample at D4's width (range 242,000 to 261,000 across the stores' widths); it is consistent with D4 completing and D5 refusing. For DIA-NN-format strings the derived boundary is **about 220,000 to 245,000 precursor rows per sample (derived, INFERRED, not measured)**: W3 (277 bytes per row) gives 242,000 at 32 rows per protein and sample, but bytes per row rise as rows per protein fall, because each sample's shared protein string is spread over fewer rows (generator strings: 260 bytes at 32 rows, 271 at 8, 286 at 4), which puts the figure at about 233,000 at 8 rows per protein and about 221,000 at 4. Only 160,000 was measured (completed). The boundary for real DIA-NN reports is not measured.
- The native route completed at D5 (rows per sample 400,000) with 1.217 to 1.302 GiB above baseline (VmHWM 1.587 to 1.672, memory.peak 1.796 to 1.889 GiB), 39.3 to 39.5 s.
- Order pair at D4 (250,000 rows per sample, both completed): run-major (sample cursor contiguous, protein cursor cohort) 0.912 to 0.914 GiB above baseline, VmHWM 1.282 to 1.284, memory.peak 1.466, 74.8 to 75.4 s; protein-major (sample cursor cohort, protein cursor contiguous) 1.043 to 1.044, VmHWM 1.412 to 1.414, memory.peak 1.558 to 1.559, 68.1 to 70.4 s. The native route at D4: run-major order 0.795 to 0.826, protein-major 0.775 to 0.816.
- Order pair at S5 (5,846,400 rows, 19,488 per sample): run-major reference 0.919 to 0.926 GiB above baseline (VmHWM 1.288 to 1.296, memory.peak 1.477 to 1.489); protein-major (O2) 1.136 to 1.196 (VmHWM 1.506 to 1.565, memory.peak 1.765 to 1.824). Native: 1.323 to 1.428 and 1.327 to 1.337.
- Equal-total pair (960,000 rows, 800 proteins each): E1 (12 runs of 80,000) reference 0.512, native 0.464 to 0.472 GiB above baseline; E2 (200 runs of 4,800) reference 0.475 to 0.486, native 0.437 to 0.471. Residual confound: E1 has 40,000 distinct peptides per sample against 2,400 in E2.

## 5. The sample filter

Unit: precursor rows per sample, after the Q-value and protein-peptide filters; the filter's input rows are the rollup's peptide-level output.
: `legacy` (arrow writer) against `physical` (fast writer)

| Store | Mode | Process peak above baseline | VmHWM | memory.peak | Seconds | Output pages |
|---|---|---|---|---|---|---|
| F3 (226,992 peptide rows in) | legacy | 0.219 to 0.224 | 0.588 to 0.594 | 0.522 to 0.534 | 1.8 | 23 pages, identical between the modes |
| F3 | physical | 0.153 to 0.159 | 0.523 to 0.528 | 0.452 to 0.456 | 2.1 | |
| F5 (2,923,200 peptide rows in) | legacy | 0.412 to 0.449 | 0.782 to 0.819 | 0.889 to 0.912 | 11.3 to 11.6 | 293 pages, identical between the modes |
| F5 | physical | 0.215 to 0.241 | 0.585 to 0.611 | 0.649 to 0.672 | 10.0 to 10.1 | |

W0 (`w0-record.md`) found the fast writer unsupported on Windows, so on that build `legacy` is the mode that can run; `physical` was measured because it is the Linux default.

## 6. Journey rules, as declared in plan.md section 7 (maximum against maximum over the repetitions, at S3 or S5)

- **Rule (a): triggered.** At S3 the reference maximum (0.352 GiB above baseline) exceeds the native maximum (0.317 GiB). At S5 it does not (0.926 against 1.428 GiB).
- **Rule (b): triggered.** `legacy` maximum exceeds `physical` maximum at S3 (0.224 against 0.159) and at S5 (0.449 against 0.241).
So the conditional journey figure (MJ) is to be measured under the declared rule; it was not run here.

## 7. Against the predictions of plan.md section 5 (stated plainly)

- Matched: identity of reference and native pages at every size where both completed; D1 to D3 complete and D5 refuses; W3 completes with a higher reference peak than D3 (0.761 against 0.704 GiB); the cursor paths (reference run-major: sample contiguous, protein cohort; protein-major: reversed); O2's peak above S5's by a few hundred MiB (0.22 to 0.27 GiB); reference seconds about 19 to 20 microseconds per row (S5: 110 s); bytes per row 257 to 277 in every store except D1 (286, the shallowest rows per protein).
- **Not predicted, or wrong:** (1) D4 (250,000), declared "on the boundary, not predicted", **completed** in both orders; (2) **D4p did not refuse and its peak was 0.13 GiB above D4's**, not 0.5 GiB above (predicted) nor 0.8 to 1.2 GiB before a refusal; (3) prediction 3's low-confidence "reference maximum below native at S3 and S5" **holds at S5 only**: the reference peak is above the native one at S2, S3, S4 and every depth row up to D4, by 0.01 to 0.23 GiB (maximum against maximum: S2 0.03, S3 0.03, S4 0.02, D1 0.10, D3 0.04, D4 0.09, D4p 0.23); (4) **E1 and E2 are not equal within the repetition spread** for the reference route (0.512 against 0.475 to 0.486 GiB); (5) the reference/native seconds ratio grows from 1.3 (S2) to 3.5 (S5), not a constant 2.6; (6) the filter job was far faster than the derived expectation; (7) the native route's process peak at S5 (1.32 to 1.43 GiB) and D5 is above the reference route's although its R heap is flat: the native route's memory is outside R's heap.

## 8. Limits

Synthetic stores of at most 5,000 proteins (2,436 at S5); run-tests R 4.6.1 with the bundle's snapshot library, outside the bundle; one Linux runner class; three jobs on two CPU models; the 3 GiB swap not measured; **nothing measured on Windows** (Windows allocator, the Windows launcher's missing memory monitor, `malloc_trim` and in-memory hashing of ticket section 11 are not in these figures); depth by rows per protein, not by more proteins; generator strings, with one DIA-NN-format input at 160,000 rows per sample; the real step's input may be a selection view (not checked); the reference route's two 10,000-protein limits (adjacent finding) and the counts accumulator's dictionary limit of about 440,000 to 470,000 distinct peptides (INFERRED) are not reached.

## 9. Cost

Job-minutes (plan + scripts + results): `m1-sizes` about 35.5, `m1-depth` about 34.4, `m1-filter` about 14.7; **84.6 job-minutes, 5.64 core-hours** against 10.3 expected and 15.4 ceiling (the M1 total of the `-t2` table). With M0 (0.93) and W0 (1.13): 7.7 core-hours spent in step one.

## 10. Facts the owner must have beside the table (result audit F-1 to F-8)

1. **Scope of the figures.** Each figure is one step (the precursor rollup, or the sample filter) in a fresh R process with the package loaded and the store open, on Linux (run-tests R 4.6.1 with the bundle's snapshot library, outside the bundle), on synthetic stores. The 0.37 GiB baseline (package loaded) is not in "above baseline"; VmHWM is the absolute figure. At small sizes about 0.08 to 0.11 GiB of the peak is a fixed first-use cost, the same on both routes.
2. **Nothing on Windows.** Not measured: Windows' allocator; that Windows has no `malloc_trim`; that the plain launcher has no memory monitor or early stop; the controller (GUI) process's own memory, which runs beside the worker on the user's machine. These are stated limits (ticket section 11), not figures.
3. **The absolute envelope measured.** Reference: process peak above baseline from 0.08 GiB (S1) to 1.20 GiB (O2, 5.8M rows, protein-major order); VmHWM at most 1.57 GiB; memory.peak at most 1.82 GiB. Native: up to 1.43 GiB above baseline (S5); VmHWM at most 1.80 GiB; memory.peak at most 1.99 GiB. Sample filter: legacy (the only mode the Windows build can run, W0) up to 0.45 GiB, physical up to 0.24 GiB (F5).
4. **Direction, and its size.** The reference route is above native by at most 0.23 GiB at the small, medium and depth sizes (resolved except at S4 in `m1-depth`). It is below native at the largest total (S5: by 0.40 to 0.51 GiB; O2: by 0.13 to 0.20). Native is above at W3 (DIA-NN-format strings). The reference route is 1.1 to 3.5 times slower, growing with size.
5. **The reference route refuses rather than growing past a per-sample size.** Measured: completes at 250,000 and refuses at 400,000 precursor rows per sample (after the Q-value and protein-peptide filters). The peak before the refusal is 0.81 to 0.83 GiB above baseline, reached in about 42 s, and the project is left unchanged. Derived (INFERRED): about 255,000 to 261,000 for these stores' strings, and about 220,000 to 245,000 for DIA-NN-format strings depending on rows per protein. Whether real deep DIA runs reach this depth is not established here (real reports were not read; VAL-423 has the DIA-NN search re-run); the owner judges how close real deep single runs come. The native route has no such per-sample limit (it completed 400,000).
6. **Limits shared by both routes (adjacent findings, not caused by this choice).** Both refuse more than 10,000 distinct `Protein.Ids`. The native route stops above 10,000 protein groups when an annotation column is present, with an unclassed error. The counts dictionary refuses about 440,000 to 470,000 distinct peptides (INFERRED). For deep human data the 10,000-protein limit may bind before the per-sample one.
7. **Not covered by the stores.** More than 5,000 proteins (S5 has 2,436); depth by more proteins rather than more rows per protein; real string widths beyond one DIA-NN-format input; whether the real rollup input is a selection view (by reading, probably not); swap (3 GiB on the runner; not measured, not expected to be used at under 2 GiB peaks with about 14.8 GB free).
8. **The conditional journey figure (MJ) is triggered under the rule declared before the run** (plan.md section 7): rule (a) at S3 (reference maximum 0.352 against native maximum 0.317) and rule (b) at S3 (0.224 against 0.159) and S5 (0.449 against 0.241). MJ is the per-step process peaks of one DIA workflow at S3 and S5 on the Windows route (reference rollup, legacy filter) and the Linux route (native rollup, physical filter): whether the Windows route's larger step peaks raise the workflow's peak, which is a user's actual limit. Cost: +35 to 70 job-minutes, about +2.3 to 4.7 core-hours expected, ceiling 1.5 times; it needs a headless DIA journey driver (not yet written), its audit and a lifecycle run: days, not hours. Two options for the owner: (i) judge now on M1 and treat adoption as provisional until MJ is read; (ii) wait for MJ. Skipping MJ departs from the declared rule and needs the owner's explicit word. What MJ could reveal is bounded by the step figures: at most 0.23 GiB at the rollup and 0.21 GiB at the filter, and the reference route is lower at the largest total.
