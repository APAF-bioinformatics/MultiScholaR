# KIT-283 step one: the memory measurement (plan, predictions and report layout)

Written before any run. Status: scripts written, nothing run, audit pending. Ticket KIT-283 r1.2 sections 2, 4, 6, 8, 9, 11, 12 and the closure check of AUDIT-KIT-283-plan-20261130 (S-1 to S-4, T-1 to T-4) govern. **No threshold is set here; the owner judges "spike" from the figures (OD-1).** Labels: READ = read in code; INFERRED = reasoning, not run.

## 1. What runs where

| Piece | File | Runs on |
|---|---|---|
| Orchestrator, one series per run-tests script | `driver.R` | Linux runner (run-tests, ubuntu-22.04, 4 cores, 16 GB) |
| One input store, own process | `gen-store.R` | same |
| One measured run, own R process | `measure.R`, started by `run-scoped.sh` | same |
| Windows survey line W0 | `survey-w0.R` | Windows and Linux `library` stage of the distributable workflow (needs a workflow step: not done here) |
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

## 4. Sizes (exact rows; 8 rows per protein and sample: 4 peptides x 2 forms)

| Id | Samples | Proteins | Rows | Rows per sample | Order | Notes |
|---|---|---|---|---|---|---|
| S1 | 8 | 140 | 8,960 | 1,120 | run | stand-in for the 8,989-row fixture (the generator needs samples divisible by 4) |
| S2 | 12 | 2,400 | 230,400 | 19,200 | run | real-bracket 230,421 |
| S3 | 12 | 4,729 | 453,984 | 37,832 | run | real-bracket 454,018 |
| S4 = D2 = E1 | 12 | 10,000 | 960,000 | 80,000 | run | one store serves the three rows |
| S5 = O1 | 300 | 2,436 | 5,846,400 | 19,488 | run | 5,846,578 in the ticket; 300 samples assumed |
| O2 | 300 | 2,436 | 5,846,400 | 19,488 | protein | the generator's order |
| E2 | 200 | 600 | 960,000 | 4,800 | run | equal total to S4 |
| D1 | 12 | 2,500 | 240,000 | 20,000 | run | |
| D3 | 12 | 20,000 | 1,920,000 | 160,000 | run | |
| D4 | 12 | 31,250 | 3,000,000 | 250,000 | run | |
| D5 | 12 | 50,000 | 4,800,000 | 400,000 | run | |
| D4p | 12 | 31,250 | 3,000,000 | 250,000 | protein | **T-2: the order pair at D4** |
| W3 | 12 | 20,000 | 1,920,000 | 160,000 | run | **T-4: DIA-NN-format strings** (UniMod tags, charge in `Precursor.Id`, `;`-joined accessions, 15-character stripped sequences), synthetic only |
| F1, F3, F5 | as S1, S3, S5 | | | | run | peptide-level stores for the filter (after the P14 rollup) |
| S6 (switch) | 300 | 10,000 | 24,000,000 | 80,000 | run | series `m2-s6`, only if S5 completed; the generator may not fit in 16 GB (an instrument failure then, recorded, not a result); the 512 MiB index limit is about 25.17M rows |

T-2 choice: the depth series runs **run-major** (the likelier order of a DIA-NN report, INFERRED) with **one protein-major point at D4** (D4p), because it adds one store, not five. Bytes per row (`object.size` of the largest sample group, 12 columns the rollup reads) and mean string lengths are in each store's `.gen.json`. Evidence columns are present as in production (`identification_peptide_count` etc.); `Protein.Ids` is the annotation column.

## 5. Predictions (committed before any run; INFERRED from the code, not run)

1. **M0:** checks a, a', b, c, c', d, e all PASS. One instrument rerun is likely (the generator-to-store path, the trace calls, the cgroup scope are new). If the scope probe fails the figures are plain and labelled so.
2. **Identity:** reference and native pages identical at every size where both complete (KIT-008: 960,000 rows). A difference stops step one (stop rule S-2).
3. **S1 to S5, both routes complete.** Reference seconds about 17 microseconds per row (KIT-008: 16.5 s at 960,000), native about 2.6 times faster. Peak above baseline: reference small at S1 to S3 (a few hundred MiB or less), growing with total rows at S4 and S5 (group index 20 bytes per row: about 117 MB at S5; counts accumulator up to 256 MiB); native higher in absolute terms at S3 to S5 (DuckDB with 8 threads in the same process). Expectation, low confidence: reference maximum is below native maximum at S3 and S5. If it is, the conditional journey (section 7) is not measured.
4. **Depth series (run-major, contiguous path).** With about 280 bytes per row in R for the generator's strings, the 64 MiB group refusal falls near 240,000 rows per sample: **D1 to D3 complete; D4 (250,000) is expected to refuse (about 9 % over, so uncertain); D5 (400,000) refuses.** The refusal message "scientific group exceeds 64 MiB" (or "complete scientific group exceeds 64 MiB"); the native route completes at D4 and D5 unless its own admission (worker cap 12 GiB) refuses. Reference peak at D3 about 0.3 to 0.8 GiB above baseline.
5. **D4p (protein-major, cohort path):** also refuses at D4; the peak before refusal is expected larger than D4's (cohort of up to 256 MiB projected bytes, several times that in R: about 1 GiB or more, per the audit).
6. **W3 (DIA-NN-format strings, 160,000 per sample):** about 330 bytes per row, so the refusal boundary moves down to about 200,000 rows per sample; W3 expected to **complete** (about 51 MiB per group) with a higher peak than D3. Uncertain by 20 %.
7. **E1/E2 (same total, 12 against 200 runs):** peaks equal within the repetition spread (the index depends on total rows; the contiguous path batches 10,000 rows).
8. **O1/O2 at S5:** O1 takes the contiguous path (`contiguous_path` event), O2 the cohort path (`cohort_read`); O2's peak above baseline larger than O1's by a few hundred MiB.
9. **Sample filter at S3 and S5:** both modes complete. Peaks and seconds not predicted beyond: `legacy` (arrow writer) streams, `physical` (fast writer) batches; page identity between the modes is genuinely unknown (50/50); either result is a finding.
10. **Refusing rows (limits, INFERRED):** the group-index limit (about 25.17M rows) is not reached below S6; the cohort limit (256 MiB projected) is not reached by any row here because the 64 MiB object-size check refuses first.

## 6. Budget (programme rule: ceiling 1.5 x expected; core-hours = job minutes x 4 / 60)

| Run | Scripts | Expected core-h | Ceiling core-h |
|---|---|---|---|
| M0 (lifecycle; S1, S2, F1; planted checks) | `driver.R series=m0` | 1.87 | 11.2 (up to four runs, VAL-54) |
| M1 (step one, split in three jobs: `m1-sizes`, `m1-depth`, `m1-filter`) | `driver.R` | 4.8 | 14.7 (one correction) |
| **Step one** | | **6.7** | **25.9** |
| W0 (survey line, Windows and Linux in ONE dispatch with `platform: both`, with M0's date; `survey-w0.R` needs a workflow step) | | 1.5 | 8.8 |
| M2 optional (S6) | `series=m2-s6` | +2.0 | +6.0 |
| MJ conditional (section 7) | | +2.3 to 4.7 | 7.0 |

**T-1: the M1 minutes are not fixed now.** M1's 72 expected minutes counted set-up and the reference's per-row time only. It omits about 72 measured runs at 20 to 30 s of container-free process start each, about 14 stores to generate (S5, O2, D5 are 4.8 to 5.8M rows) and one 4.8M-row store copy per run. M0 measures (`results.tsv`: `overhead_seconds`; `stores.tsv`: `seconds` and rows per store; generation rate) the per-run overhead and the per-row generation rate; **M1's expected minutes and its 1.5 x ceiling are re-derived from them before M1 is sent**, and M1 is split further (the request drafts already split it into three jobs) if one job's scripts would pass the 280-minute step limit. The `timeout_minutes` in the drafts are placeholders until then.

## 7. The conditional journey figure (MJ), rule declared now

MJ (per-step process peaks of one DIA journey at S3 and S5; +2.3 to 4.7 core-hours expected, ceiling 7.0) is measured **if either**: (a) at S3 or S5 the reference rollup's maximum peak above baseline over its repetitions **exceeds** the native rollup's maximum over its repetitions; or (b) Windows will use the sample filter's `legacy` mode (ticket 5.4, second branch) and at S3 or S5 `legacy`'s maximum exceeds `physical`'s maximum. "Exceeds" is on the repetition ranges (maximum against maximum), nothing more. This is a rule for measuring more, not a pass threshold.

## 8. The report table (absolute GiB; for each measured size, written by the coordinator from `results.tsv`)

| Size | Rows in / out | Samples | Rows per sample | Bytes per row | Route | Process peak above baseline GiB (min to max) | VmHWM GiB (min to max) | Baseline VmRSS GiB | R heap peak above baseline GiB | End-of-run RssAnon / RssFile GiB (not at the peak) | Run's cgroup memory.peak GiB (page cache included) | Seconds (min to max) | Cursor path (events) | Identity |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|

One row per route (reference, native) per size, then the ratio reference / native for peak and seconds, **always beside the absolute figures**. A refused route reads "refused (class, message)" with "peak before refusal x GiB" in its own column, and has no ratio. The filter's two modes at S3 and S5 use the same columns plus pages equal between modes (yes/no, a finding). Reference points, stated without judgement: the application's 4 GiB start-up headroom and 2 GiB host floor (`R/utils_workflow_execution.R:676`); this runner's memory as printed in `env.txt`; 8, 16 and 32 GB machines as common user sizes. The development laptop's memory is not used. The report states: on Windows the choice is the reference route or no DIA; and what the figures do not show (Windows memory behaviour, allocator differences between platforms, the Windows-only effects of ticket section 11, the page-cache composition, real DIA-NN string widths, whether the step's real input is a view). The depth at which the reference route refuses (from D1 to D5, D4p, W3) is given in rows per sample, for the generator's strings and for the DIA-NN-format strings, as an interval, with the INFERRED boundary for real DIA-NN strings stated as such.

## 9. Stop rules

- Identity of the two routes fails at any size: stop and report (S-2).
- An instrument defect with no result: fix and rerun, at most three (VAL-54); a result keeps one correction.
- Generation fails (a store missing) for S5, O2, D5 or S6: recorded as an instrument failure in `stores.tsv`, the series continues; the missing rows are reported as missing, not as results.
- No run is sent before the auditor's read of these files.
