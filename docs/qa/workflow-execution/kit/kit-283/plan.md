# KIT-283 step one: the memory measurement (plan, predictions and report layout)

Written before any run. Status: scripts written, nothing run, audit pending. Ticket KIT-283 r1.2 sections 2, 4, 6, 8, 9, 11, 12 and the closure check of AUDIT-KIT-283-plan-20261130 (S-1 to S-4, T-1 to T-4) govern. **No threshold is set here; the owner judges "spike" from the figures (OD-1).** Labels: READ = read in code; INFERRED = reasoning, not run.

## 1. What runs where

| Piece | File | Runs on |
|---|---|---|
| Orchestrator, one series per run-tests script | `driver.R` | Linux runner (run-tests, ubuntu-22.04, 4 cores, 16 GB) |
| One input store, own process | `gen-store.R` | same |
| One measured run, own R process | `measure.R`, started by `run-scoped.sh` | same |
| Windows survey line W0 | notes in the Windows branch of `packaging/verify/check-internal.R` (and `survey-w0.R` stand-alone) | the existing Windows `library` step "Check: the internal packages"; one dispatch `stage: library, platform: windows` on `kit-283`, no workflow change |
| Request drafts, not sent | `requests/*.json` | to go to `.github/run-tests/requests/` of branch `run-tests` after the audit |

Deviation from ticket 4.1 ("Where": the `library` stage of the distributable workflow, containers of `linux-bare-container.sh`): the measurement runs through run-tests scripts, the only mechanism that may be used without a workflow change. R is run-tests' R 4.6.1 with the snapshot library and `R CMD INSTALL` of the commit, not the bundle's R; the native rollup is built there (`run-tests.yml` builds the DIA manifest). The per-container `memory.peak` is replaced by a per-run **transient cgroup scope** (`sudo systemd-run --scope`, `run-scoped.sh`): the same kernel counter, read inside the scope at the end of each run, so it belongs to that run alone. M0 proves the scope works (`scopeProbe`, checks a and a'); if it does not, every run prints "shared job cgroup (not per run)" and the figure is not used. The audit should decide whether this substitution is acceptable or M0/M1 must go through the workflow.

## 2. Entry points measured

| Row | Entry point | file:line |
|---|---|---|
| reference rollup | `computeDIAReferencePrecursorRollup(manager, reference, "legacy")` | `R/utils_workflow_dia_qc_rollup.R:1327` (branch `:1329-1332` -> `computeSavedWorkflowPrecursorRollup` `:90` -> `persistIndexedWorkflowPrecursorRollup` `:1209`) |
| native rollup | the same function with `"P14"` | -> `computeDIARelationalRollup` `R/utils_workflow_dia_relational_rollup.R:398`; default worker cap 12 GiB as the in-process GUI path |
| sample filter, `legacy` and `physical` | `computeDIAReferenceSampleFilter(manager, reference, list(peptides_per_sample_cutoff = 1L, inclusion_list = character()), output_mode)` | `R/utils_workflow_dia_qc_rollup.R:1819`; cutoff 1 keeps every sample (the full write) |
| input store | `PeptideQuantitativeDataDiann` + `manager$saveState("input", ...)` (as `tests/testthat/test-workflow-execution-adapters.R:2-9`) | `gen-store.R` |
| peptide-level store for the filter (stage `rolled`) | `runDIAReferencePrecursorRollup(workflow)` (native, in the generating process) | `R/utils_workflow_dia_qc_rollup.R:245` |
| rows | `makeWorkflowPrecursorChunk` (generator) | `tests/testthat/helper-workflow-checkpoint-fixtures.R:129` (read, not edited) |

Not measured: the counts reference saved after both routes (`saveDIALargeFilteringCountsReference`, shared code) is inside `computeDIAReferencePrecursorRollup`, so it is measured with both. The step's finishing bookkeeping (`finishDIAReferencePeptideStep`) is not (shared, same code on both routes).

## 3. The instrument

- Own fresh R process per run; store copied fresh (`cp -a`) per run, copy deleted after.
- Baseline: package loaded, store opened, `gc(full = TRUE, reset = TRUE)`; the kernel peak mark is reset by writing 5 to `/proc/self/clear_refs`; so **VmHWM at the end is the peak since baseline** and the figure reported is VmHWM minus baseline VmRSS ("peak above baseline"). Also printed: VmHWM before the reset (planted check e: package load and store open only, no generation), baseline VmRSS.
- R heap peak above baseline = `gc()` "max used" (Ncells + Vcells) minus the baseline's heap in use (KIT-150 definition).
- `RssAnon`, `RssFile`: **end-of-run values, not the composition at the peak** (labelled so in every table).
- `memory.peak` of the run's own cgroup scope, read before anything else runs after the operation; includes page cache; a cross-check, not the lead figure.
- Identity (page hashes, `kitFingerprintTablePages`, summary hash) is computed AFTER the peak is read.
- Cursor path: `trace()` on `openWorkflowTableGroups` (records the group column and `is.null(scope$view)`, S-4), `openWorkflowContiguousGroups` and `readWorkflowGroupCohortBlocks`; the events are in every row. A run-major input that still shows `cohort_read`, or `view_null=FALSE`, is reported as such and the contiguous path is then reported as not measured. Note: the inputs here are saved directly, so they are not views; the real step's input after the two filters may be a view (not resolved here, a stated limit).
- A refusal (condition class in `saved_entity_limit`, `workflow_execution_unsupported`, `dia_rollup_unavailable`, `saved_entity_unsupported`) is a result: status `refused`, class and message recorded, and the peak is labelled `before_refused` (S-3): the peak reached before the refusal, never a route figure, never a denominator. Any other error is `failed`; no JSON at all is `no_result`.
- Repetitions: three counterbalanced at S3, S5 and the filter at S3, S5 (R N | N R | R N); two elsewhere (R N | N R). Minimum and maximum are reported; a difference inside the spread is stated as not resolvable.

## 4. Sizes (exact rows; revised after the implementation audit, B-5, B-11)

**Why revised.** Both routes refuse above 10,000 distinct `Protein.Ids` (the counts accumulator, `R/func_prot_qc_filtering_progress_helpers.R:773-775`) and the native route stops above 10,000 protein groups with an annotation column (`R/utils_workflow_dia_relational_rollup.R:170-171`). So no store has more than 5,000 proteins here except where the real-bracket sizes need fewer; depth is varied by **rows per protein and sample** (peptides per protein x 2 forms), not by proteins. The previous S4 and S6 sat exactly at 10,000 proteins and are moved under (5,000). These two limits are an adjacent finding, reported to the owner, not fixed.

| Id | Samples | Proteins | Peptides x forms | Rows per protein and sample | Rows | Rows per sample | Order | Notes |
|---|---|---|---|---|---|---|---|---|
| S1 | 8 | 140 | 4 x 2 | 8 | 8,960 | 1,120 | run | stand-in for the 8,989-row fixture (samples divisible by 4) |
| S2 | 12 | 2,400 | 4 x 2 | 8 | 230,400 | 19,200 | run | real-bracket 230,421 |
| S3 | 12 | 4,729 | 4 x 2 | 8 | 453,984 | 37,832 | run | real-bracket 454,018 |
| S4 = D2 | 12 | 5,000 | 8 x 2 | 16 | 960,000 | 80,000 | run | was 10,000 proteins |
| S5 = O1 | 300 | 2,436 | 4 x 2 | 8 | 5,846,400 | 19,488 | run | 300 samples assumed |
| O2 | 300 | 2,436 | 4 x 2 | 8 | 5,846,400 | 19,488 | protein | the generator's order |
| D1 | 12 | 5,000 | 2 x 2 | 4 | 240,000 | 20,000 | run | |
| D3 | 12 | 5,000 | 16 x 2 | 32 | 1,920,000 | 160,000 | run | |
| D4 | 12 | 5,000 | 25 x 2 | 50 | 3,000,000 | 250,000 | run | |
| D5 | 12 | 5,000 | 40 x 2 | 80 | 4,800,000 | 400,000 | run | |
| D4p | 12 | 5,000 | 25 x 2 | 50 | 3,000,000 | 250,000 | protein | T-2: the order pair at D4 |
| W3 | 12 | 5,000 | 16 x 2 | 32 | 1,920,000 | 160,000 | run | T-4: DIA-NN-format strings (UniMod tags, charge in `Precursor.Id`, `;`-joined accessions, 15-character stripped sequences), synthetic only |
| E1 | 12 | 800 | 50 x 2 | 100 | 960,000 | 80,000 | run | B-11: proteins equal in E1 and E2 |
| E2 | 200 | 800 | 3 x 2 | 6 | 960,000 | 4,800 | run | equal total and equal proteins to E1 |
| F1, F3, F5 | as S1, S3, S5 | | | | | | run | peptide-level stores for the filter (after the native rollup) |
| S6 (switch) | 300 | 5,000 | 8 x 2 | 16 | 24,000,000 | 80,000 | run | series `m2-s6`, only if S5 completed; the generator may not fit in 16 GB (an instrument failure then); the index limit is about 25.17M rows |

T-2 choice: the depth series runs run-major (the likelier order of a DIA-NN report, INFERRED) with one protein-major point at D4 (D4p). Bytes per row and mean string lengths are in each store's `.gen.json`, copied into the result folder (`stores/`).

## 5. Predictions (committed before any run; INFERRED from the code, not run; rewritten after the audit)

1. **M0:** checks a, a', b, c, c', c'' (a refusal raised inside the reference route's write callback keeps its class), d, e all PASS. One instrument rerun is likely.
2. **Identity:** reference and native pages identical at every size where both complete (KIT-008: 960,000 rows). A difference stops step one (S-2).
3. **S1 to S5, both routes complete.** Reference seconds about 17 microseconds per row (KIT-008: 16.5 s at 960,000), native about 2.6 times faster. Peak above baseline: reference small at S1 to S3 (a few hundred MiB or less), growing with total rows at S4 and S5 (group index 20 bytes per row: about 117 MB at S5; the protein cursor's cohort of up to 256 MiB projected, which at 5.8M rows is one cohort of the whole table; the counts accumulator up to 256 MiB). Native higher in absolute terms at S3 to S5 (DuckDB with 8 threads in the same process). Low confidence: the reference maximum is below the native maximum at S3 and S5; then the conditional journey is not measured.
4. **Depth series (run-major).** `object.size` of a delivered group is about 258 to 276 bytes per row for the generator's strings (numeric and pointer columns about 80 bytes; unique strings with R's small-vector size classes about 178 to 190; the source-order attribute a few more). The 64 MiB refusal therefore falls at **about 243,000 to 260,000 rows per sample: D4 (250,000) sits ON the boundary** (about 4 % over at 280 bytes per row, about 0 % at 268; either outcome is possible and is not predicted). **D1 to D3 complete (160,000 rows is about 41 MiB); D5 (400,000, about 102 MiB) refuses** ("scientific group exceeds 64 MiB" or "complete scientific group exceeds 64 MiB"). The native route completes at D4 and D5 unless its own admission (worker cap 12 GiB) refuses. Reference peak at D3: about 0.3 to 0.8 GiB above baseline. The report gives the refusal depth as the interval between the deepest completed and the shallowest refused row.
5. **D4p (protein-major, sample cursor on the cohort path):** 256 MiB of projected bytes at about 92 projected bytes per row is about 11 whole samples (about 2.75M rows) read into R at once, about 0.75 GiB, before the 64 MiB check on the first delivered group. If D4 refuses, D4p refuses too and its **peak before refusal is expected larger than D4's, about 0.8 to 1.2 GiB**; if D4 completes, D4p completes with a peak about 0.5 GiB above D4's. Which cursor path ran is the sample cursor's, from the tagged events.
6. **W3 (DIA-NN-format strings, 160,000 per sample):** R's size classes make the longer strings only about 5 to 10 % more bytes per row (unique strings about 194 against about 178), so W3 completes (about 45 MiB per group) and the refusal boundary for such strings is about 6 % shallower than for the generator's, near 230,000 to 245,000. The real DIA-NN boundary stays INFERRED beyond this. The cohort cap counts 8 bytes per string whatever its length, so the cohort peak does not change with width.
7. **E1/E2 (same total, same 800 proteins; 12 against 200 runs):** peaks equal within the repetition spread; a difference would come from the sample count alone.
8. **O1/O2 at S5:** the sample cursor takes the contiguous path on O1 and the cohort path on O2 (events tagged by group column); the protein cursor takes the cohort path on O1 (run-major makes protein groups scattered) and the contiguous path on O2. O2's peak above baseline is expected larger than O1's by a few hundred MiB.
9. **Sample filter at S3 and S5:** both modes complete. Peaks and seconds are not predicted; page identity between the modes is genuinely unknown (50/50); either result is a finding.
10. **Limits not reached:** the group-index limit (about 25.17M rows) is not reached below S6; the cohort limit (256 MiB projected) is not reached by any row because the 64 MiB object-size check refuses first; the 10,000-protein limits are not reached (at most 5,000 proteins).

## 6. Budget (programme rule: ceiling 1.5 x expected; core-hours = job minutes x 4 / 60)

| Run | Scripts | Expected core-h | Ceiling core-h |
|---|---|---|---|
| M0 (lifecycle; S1, S2, F1; planted checks) | `driver.R series=m0` | 1.87 | 11.2 (up to four runs, VAL-54) |
| M1 (step one, split in three jobs: `m1-sizes`, `m1-depth`, `m1-filter`) | `driver.R` | 4.8 | 14.7 (one correction) |
| **Step one** | | **6.7** | **25.9** |
| W0 (survey line: one dispatch `stage: library, platform: windows`; may follow the figures, must precede the product change) | | 1.5 | 8.8 |
| M2 optional (S6) | `series=m2-s6` | +2.0 | +6.0 |
| MJ conditional (section 7) | | +2.3 to 4.7 | 7.0 |

**T-1: the M1 minutes are not fixed now.** M1's 72 expected minutes counted set-up and the reference's per-row time only. It omits about 72 measured runs at 20 to 30 s of container-free process start each, about 14 stores to generate (S5, O2, D5 are 4.8 to 5.8M rows) and one 4.8M-row store copy per run. M0 measures (`results.tsv`: `overhead_seconds`; `stores.tsv`: `seconds` and rows per store; generation rate) the per-run overhead and the per-row generation rate; **M1's expected minutes and its 1.5 x ceiling are re-derived from them before M1 is sent**, and M1 is split further (the request drafts already split it into three jobs) if one job's scripts would pass the 280-minute step limit. The `timeout_minutes` in the drafts are placeholders until then.

**T-1 re-derived from M0 (2026-11-30, `m0-record.md`).** Measured: per-run overhead 4.0 s (R start, load, open, identity hashing; plus an untimed copy), store generation 3.7 s fixed plus 25.5 microseconds per row (to 230,400 rows only), a rolled store about 2.7 s plus about 20 microseconds per row more (assumed, one point), reference 20 microseconds per row (+0.6 s), native 8.4 microseconds per row (+2.1 s), library install 11.5 min before the driver starts (every job pays it). Unmeasured and assumed: generation above 230,400 rows is linear (S5, O2, D5, S6 may not be), the copy costs 0.5 microseconds per row, identity hashing 1.3 microseconds per input row, the filter 25 microseconds per row. The ceiling is 1.5 x the expected job minutes (core-hours = job minutes x 4 / 60):

| Request | Script minutes (expected) | Job minutes expected / ceiling | Core-h expected / ceiling | Script `timeout_minutes` |
|---|---|---|---|---|
| `m1-sizes` (36 runs, 8 stores) | 29.8 | 41.3 / 62.0 | 2.76 / 4.13 | 45 |
| `m1-depth` (28 runs, 7 stores) | 26.6 | 38.1 / 57.1 | 2.54 / 3.81 | 40 |
| `m1-filter` (12 runs, 2 rolled stores) | 22.8 | 34.3 / 51.4 | 2.29 / 3.43 | 35 |
| **M1 total** | 79.2 | **113.7 / 170.5** | **7.58 / 11.4** | |
| `m2-s6` (optional, unchanged request) | 23.2 | 34.7 / 52.1 | 2.32 / 3.47 | 120 (unchanged) |

M1 is 113.7 job-minutes in three jobs (the auditor expected 90 to 110 in one job; three jobs pay three installs). One correction of the largest job adds at most 4.1 core-hours. Step one then stands at M0 spent 0.93 + M1 7.6 = about 8.5 core-hours expected (ticket: 6.7), ceiling about 0.93 + 11.4 + 4.1 = 16.4 (ticket: 25.9). No job comes near the 280-minute step limit. Superseded request drafts (never pushed): `requests/kit283-m1-sizes-eec7adef.json`, `kit283-m1-depth-eec7adef.json`, `kit283-m1-filter-eec7adef.json` (timeouts 240, 240, 150); their replacements are `requests/kit283-m1-{sizes,depth,filter}-eec7adef-t1.json`. `kit283-m0-eec7adef.json` was sent and ran; `kit283-m2-s6-eec7adef.json` is unchanged.

## 7. The conditional journey figure (MJ), rule declared now

MJ (per-step process peaks of one DIA journey at S3 and S5; +2.3 to 4.7 core-hours expected, ceiling 7.0) is measured **if either**: (a) at S3 or S5 the reference rollup's maximum peak above baseline over its repetitions **exceeds** the native rollup's maximum over its repetitions; or (b) Windows will use the sample filter's `legacy` mode (ticket 5.4, second branch) and at S3 or S5 `legacy`'s maximum exceeds `physical`'s maximum. "Exceeds" is on the repetition ranges (maximum against maximum), nothing more. This is a rule for measuring more, not a pass threshold.

## 8. The report table (the report names the environment: "run-tests R 4.6.1 with the bundle's snapshot library, outside the bundle; Linux", E-3; if the per-run scope does not work, `memory.peak` is printed as "shared job cgroup (not per run)" and not used, and `VmHWM` is the lead figure, E-4; the peak before a refusal has its own column) (absolute GiB; for each measured size, written by the coordinator from `results.tsv`)

| Size | Rows in / out | Samples | Rows per sample | Bytes per row | Route | Process peak above baseline GiB (min to max) | VmHWM GiB (min to max) | Baseline VmRSS GiB | R heap peak above baseline GiB | End-of-run RssAnon / RssFile GiB (not at the peak) | Run's cgroup memory.peak GiB (page cache included) | Seconds (min to max) | Cursor path (events) | Identity |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|

One row per route (reference, native) per size, then the ratio reference / native for peak and seconds, **always beside the absolute figures**. A refused route reads "refused (class, message)" with "peak before refusal x GiB" in its own column, and has no ratio. The filter's two modes at S3 and S5 use the same columns plus pages equal between modes (yes/no, a finding). Reference points, stated without judgement: the application's 4 GiB start-up headroom and 2 GiB host floor (`R/utils_workflow_execution.R:676`); this runner's memory as printed in `env.txt`; 8, 16 and 32 GB machines as common user sizes. The development laptop's memory is not used. The report states: on Windows the choice is the reference route or no DIA; and what the figures do not show (Windows memory behaviour, allocator differences between platforms, the Windows-only effects of ticket section 11, the page-cache composition, real DIA-NN string widths, whether the step's real input is a view). The depth at which the reference route refuses (from D1 to D5, D4p, W3) is given in rows per sample, for the generator's strings and for the DIA-NN-format strings, as an interval, with the INFERRED boundary for real DIA-NN strings stated as such.

## 9. Stop rules

- Identity of the two routes fails at any size: stop and report (S-2).
- An instrument defect with no result: fix and rerun, at most three (VAL-54); a result keeps one correction.
- Generation fails (a store missing) for S5, O2, D5 or S6: recorded as an instrument failure in `stores.tsv`, the series continues; the missing rows are reported as missing, not as results.
- **Environment gate (B-3, E-1):** if `diaRollupNativeInfo()` or `workflowFastWriterInfo()` is refused by the environment, the driver stops with an instrument failure before any run; it is never a refusal row.
- **Failed store (B-2):** a failed generation is renamed `<id>.failed`; its rows are `no_store` (instrument), not results.
- No run is sent before the auditor's read of these files.

**T-1 restated after the auditor's re-read (2026-11-30; coordinator; AUDIT-KIT-283-impl-20261130, "re-read before M1": AFTER, timeouts only).** The `-t1` timeouts extrapolated M0's rates far beyond the 230,400 rows it measured. Conservative factors for the terms outside the measured range: store generation x2 above 230,400 rows, operations x1.3 above 960,000 rows, the sample filter at 50 microseconds per row. The requests sent are the `-t2` files (same `package_commit` eec7adef, scripts unchanged, so no new lifecycle run); the `-t1` and the first three M1 files are superseded and were never pushed.

| Request | Script expected (min) | Script timeout (min) | Job minutes expected / ceiling |
|---|---|---|---|
| `kit283-m1-sizes-eec7adef-t2` | about 40.5 | 61 | 52 / 78 |
| `kit283-m1-depth-eec7adef-t2` | about 36 | 54 | 47.5 / 71 |
| `kit283-m1-filter-eec7adef-t2` | about 43 | 65 | 54.7 / 82 |
| **M1 total** | | | **about 154 / 231 (10.3 / 15.4 core-hours)** |

With M0's 0.93 core-hours this stays inside the ticket's step-one ceiling of 25.9. A script that reaches its timeout is an instrument event (no figure judged): VAL-54 applies.
