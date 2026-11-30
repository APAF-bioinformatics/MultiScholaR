# KIT-276 predictions (committed before R1 and before R2)

R1 = the tests-only commit against itself on the runner (one job, `base_commit` none): each new row at the stated value.
"By value" = an expectation fails with a value, no error before it. Ruling of 2026-11-26: T1 asserts the record's steps,
T2 the report-level text; T18 and T17 assert both mismatch readings.

| Row | Base (tests-only commit) | Head (fix) |
|---|---|---|
| T1 (in process, worker) | history ends `cf, ruv_covariates`: FAILS by value (history, record steps); the DA guard (`w_terms` empty, `ruv_mode` none) passes | passes |
| T2 | covariates Methods paragraph and Results text printed: FAILS by value | passes |
| T3 | history ends `ruv_covariates, ruv_corrected`; two RUV steps in the record: FAILS by value | passes |
| T4 | head stays `ruv_covariates`; old text: FAILS by value | passes |
| T5 | head stays `ruv_corrected`, DA mode "correction": FAILS by value | passes |
| T6 | precondition passes (DA current, enrichment product present); after the Skip status "current": FAILS by value | passes |
| T7 | no refusal (old Skip text): FAILS by value | passes |
| T7b | nothing dispatched (`list()`): FAILS by value | passes |
| T8 | summary assigned never, holders keep the run's values: FAILS by value; the first-correlation guard and the builds guard pass | passes |
| T8m | `finish` rejects the new argument: the captured error string FAILS the `NA` expectation by value | passes |
| T19 | recorded call `list(final = "FINAL")` for the RUV head: FAILS by value; the no-RUV head call passes | passes |
| T8b | `ruv_mode` "covariates", applied TRUE, `ruv_k` set: FAILS by value | passes |
| T8c (three call sites) | file stays, study parameters print the section: FAILS by value (each of three) | passes |
| T9 | limpa summary stays: FAILS by value; the other three routes pass (untouched) | passes |
| T12, T13 | pass | pass |
| T14 | first part passes; the DA and the correlation leave `ruv_covariates`: FAILS by value | passes |
| T15 | `ruv_covariates` still listed, selection allowed: FAILS | passes |
| T16 | passes | passes |
| T17 | replay refused (`workflow_replay_invalid` captured as the value): FAILS by value | replay states equal the history; mismatches over the origin map exactly `ruv_covariates/missing`; over the history's states none |
| T18 | history `cf, rc, rk`; replay refused (class captured): FAILS by value | replay states equal the history; (i) listed none; (ii) exactly `ruv_corrected/missing` |
| note 1.5 | `ruv_covariates_cancor.png` stays: FAILS by value | passes |
| `test-workflow-integration-input.R:703` | `ruv_corrected` is still in the history: FAILS by value | passes |

Stop rules: T1, T4 or T18 passing on the base; a guard (T12, T13, T16) failing on the head; any other stored value moving.
R2 (base = the tests-only commit, head = the fix; the R2 grep list of 97 files at the request; R CMD check both sides):
the new file only-on-head... passes completely on head; `test-prot-norm-core.R`, `test-kit244-limpa-pass-through.R`,
`test-kit206-...`, `test-kit248-...`, `test-kit257-...`, `test-kit129-run-path.R`, `test-dia-limpa-ruv-rules.R`,
`test-workflow-analysis-record.R`, `test-module-ci-prot-dia-limpa.R`, every other file: `same`;
`test-workflow-integration-input.R`: `fixed` (the declared edit); R CMD check identical.
Instrument risks recorded in advance (repaired only as VAL-54 mechanics): the mocked non-function binding in T19, the
enrichment recipe in T6, the replay harness paths in T17 and T18.

## Addendum before R3 (instrument repair 2 of 3, declared before sending)

R2 (45784213557) showed T2's last expectation failing on the head because the fixture's DPC state has no step record, so the
template did not take the limpa route (its R1 base failure count of 1 already showed two of T2's three expectations passing
on the base for the same reason). The repair gives the report chunks the DPC step as test-kit227's E7 does; no expectation
or text changes. Predicted with it: T2 on the base (tests-only e6f83d43) fails all three expectations by value (covariates
Methods paragraph, covariates Results caption, the two-stage text absent); on the head (fix 79e77621) it passes. R3 runs the
new file only, base against head.

## Addendum: the further bounded correction (VAL-389), committed before the small run

Base = 7649808b (the branch with row T8d and without the one line); head = the branch with
`metadata["ruv_optimization_result"] <- list(NULL)` in the `run$ruv_mode`-is-NULL branch of `refreshDIANativeSummaryArchive`.
- T8d on the base: the sweep is kept: `metadata$ruv_optimization_result` is not NULL, `ruv_optimization_results.RDS` is back and
  the study parameters print the section: FAILS by value (the fields `ruv_mode` "none", `ruv_applied` FALSE and `ruv_k` NULL pass).
  On the head: passes.
- The precondition rows of T8d (the export wrote the file; the Skip removed it) pass on both; `protSummaryRefreshArchive`
  returns NULL (refreshed) on both. If it returns the stale text instead (the KIT-206 guard comparing the head with the
  export's RUV reference), T8d fails on both sides at that expectation: that is a miss, and I stop and hand back.
- Every other row of the new file: as in R3 (195/0 on the head). `test-kit216-prot-session-after-enrichment.R`: `same`
  (its refresh rows take the `run$ruv_mode` branch).

## Addendum: the diagnostic row T8e (VAL-397 (b)), committed before its run

Row T8e: export at the RUV head, "Skip RUV", the correlation filter applied again at the same threshold (0.5), then
`protSummaryRefreshArchive`; the row prints `refresh_text`, `file_back`, `archive_ruv_mode`, `archive_sweep_present` and asserts
the project file is absent and the newest archive holds no sweep.
- Result A (no path writes it back): the refresh is refused with "The session file was not updated: the current table is not the
  one the last session export saved ..." (the guard compares the head's table with the export's RUV state), `file_back` FALSE,
  the newest archive is the export's own (the unrefreshed one; its `ruv_optimization_result` is then the export's sweep, so the
  second assertion shows that archive, not a refresh). A would-be miss of the row's own second assertion in this case is why
  the archive assertion is read together with `refresh_text`: with the refusal text the archive is unchanged by the refresh.
  Expected on the tests-only tree: the first assertion passes; the second FAILS by value (the export's archive holds the sweep:
  it was exported at the RUV head). That is the unchanged archive, not a write-back.
- Result B (a path writes it back): the refresh returns NULL (it ran) and `file_back` TRUE: the finding stands; I stop.
Decision rule: refusal text shown and `file_back` FALSE = Result A, finding withdrawn; NULL text with `file_back` TRUE = Result B.

## Addendum: the comparison run R6 after the withdrawal (VAL-397), committed before the run

Base = 2464cd21 (the branch before the VAL-389 change; the new file without T8d and T8e). Head = the commit that removes the
VAL-389 line and rewrites T8d and T8e. Files: `test-kit276-ruv-superseded.R` and `test-kit216-prot-session-after-enrichment.R`.
- `R/` on the head equals the base's, so every row common to both is the same; the base's file has no T8d or T8e.
- New file: base 195 passed / 0 failed (R3's head), head 195 + the expectations of the rewritten T8d and T8e, 0 failed (verdict
  count-changed or fixed, no failure on either side). The rewritten rows pass: the refresh is refused with the stated text, the
  file is absent, the archives and the exported fields are unchanged, no study-parameters section.
- `test-kit216-prot-session-after-enrichment.R`: same 152/0/1.
- Any failure on the head, or a failure on the base, is unpredicted: stop and hand back.

## Addendum: the third path, row T8f (VAL-409, closure check of 2026-11-30), committed before its run

Row T8f drives the path of the auditor's closure check through the package's own functions: an export at the RUV head
(`k276Export`); the archive opened as the DA tab's "Load session" opens it (`openDIANativeSession`, `adoptDIANativeSession`,
`R/mod_prot_da_handlers_load_session.R:44-48`) and the Normalisation tab's restore (`restoreProtNormTabState`, which sets
`correlation_filtered_obj` to the correlation state, `R/mod_prot_norm_observer_helpers.R:251`); export again at the RUV head of the
reopened session; "Skip RUV"; `protSummaryRefreshArchive`. NOT run through the real handler: the handler needs a Shiny session and
inputs. The one assignment of it that matters (`workflow_data$ruv_optimization_result <- session_data$ruv_optimization_result`,
`:233-234`) is copied in the test from the `session_data` that `adoptDIANativeSession` returns, and the row says so. The row prints
`refresh_text`, `file_back`, `new_archives`, `archive_ruv_mode`, `archive_sweep_present`.
Asserted: the preconditions (head `ruv_covariates`; the restored correlation reference is the correlation state; the bus holds the
sweep; the export guard passes; the Skip removed the file); the sweep file is NOT written back; a refresh that wrote a new session
file holds no sweep, a refused one leaves the export's own file unchanged (the newest archive is then the second export's, which
holds the sweep by design); no study-parameters section.
- Result A (the refresh is refused, or it runs and writes a sweep-free file; I01 stays withdrawn): `refresh_text` is the
  "session file was not updated" text with `file_back` FALSE and `new_archives` 0, or `<NULL: refreshed>` with `file_back` FALSE and
  `archive_sweep_present` FALSE. The row passes (0 failures in the new file).
- Result B (the refresh runs and writes the sweep back; the finding stands): `refresh_text` `<NULL: refreshed>`, `file_back` TRUE
  and/or `archive_sweep_present` TRUE with `new_archives` >= 1; the row fails by value at the file or the archive expectation.
- Decision rule: `file_back` TRUE, or a new archive holding a sweep = B; everything else with a passing row = A. My reading of the
  code predicts B (the guard passes on identical entities and the no-RUV branch keeps the export's sweep), as the auditor infers.
- Anything else (an error in the row's preconditions or in the reopen mechanics before the refresh) is neither: it is judged under
  the VAL-54 instrument rule if no result was produced, and otherwise I stop.

## Addendum: R8, the VAL-409 comparison after Result B (committed before the line is restored)

Base = fcd825d5 (tests with T8f, without the line); head = the commit that restores
`metadata["ruv_optimization_result"] <- list(NULL)` in the `run$ruv_mode`-is-NULL branch of `refreshDIANativeSummaryArchive`.
Files: `test-kit276-ruv-superseded.R`, `test-kit216-prot-session-after-enrichment.R`; ceiling 4.4 core-hours.
- New file: base 225 passed / 3 failed (T8f at the file, the archive sweep and the study-parameters section, as R7c);
  head 228 passed / 0 failed (the line clears the exported sweep, so the file is not written, the archive holds none and the
  section is absent); verdict `fixed`. T8d and T8e (refused refresh) pass on both sides.
- `test-kit216-prot-session-after-enrichment.R`: same 152/0/1 (its refresh rows take the `run$ruv_mode` branch).
- Any other verdict: stop and hand back.
