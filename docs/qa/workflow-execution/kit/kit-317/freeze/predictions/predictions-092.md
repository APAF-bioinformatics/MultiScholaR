# KIT-317 r0.5, slot S2: the 19 `first_pass_nulls` predictions re-derived from KIT-313 as landed

**Status: sections 1 to 8 are the head-A derivation (2026-12-05); section 9 is the head-B re-derivation (2026-12-06), which supersedes them where they differ. S2 is CLOSED at head B (coordinator rulings 2026-12-06); four rows state "refusal possible, statistic not yet observed" (section 9.4).** Earlier status: provisional, head A; re-derived at head B (coordinator ruling, 2026-12-05). KIT-313's section 5 (lifecycle, 5.2 simulator, 5.3 calibration, 5.4 public sets) and its head B run before the KIT-317 freeze. Everything below is the head-A derivation and stands until then. At head B the 19 rows are re-derived; a row whose prediction then rests on a KIT-313 5.4 run of the same units is declared a reproduction of that run (run id and read date), not an independent prediction (rule written into 4.2). The transcriptomics thresholds withdrawn in D4 (accepted for head A) are revisited there with the 5.2/5.4 evidence.

Written 2026-12-05 (coordinator lane, derivation and text only). Nothing was run, no code was changed, nothing was committed. Git-ignored draft beside `KIT-317-r0.5-draft.md`; the proposed rows are `r0.5-S2-rows.tsv` (the 22 columns of the r0.4 table, the 19 `first_pass_nulls` rows in r0.4 order). The pinned r0.4 files are untouched (`r0.4/SHA256SUMS.pin` checks OK).

**Integrity.** Read: AGENTS.md; the r0.5 draft (4.0, 4.2, 8.1, 11, 15) and its changes file; `r0.4/counted-predictions-0.9.2-r0.4.tsv` and `r0.4/make_pred.py`; `tickets/kit/KIT-313.md`; `docs/qa/workflow-execution/kit/kit-313/` (`outcome.md`, `runs.tsv`, `predictions.md`); `AUDIT-KIT-313-impl-20261205.md` (head); ledger VAL-555, VAL-556, VAL-592, VAL-596 to VAL-599; DISPATCH-STATE (KIT-313 lines); the 0.9.1 results audit `AUDIT-KIT-296-299-results-20261204.md` (aggregates only); `kit-124/outcome.md` (arm definitions only); `R/` and `tests/` at `b51b7ba1` by `git show` and `git grep` only; `k317-harness-lib.R` at `kit-317-harness` `091045462` by `git show`. Not opened: `data/benchmark/`, any job log, any 0.9.2 result (none exists). `git diff b51b7ba1 HEAD -- R/` is empty (HEAD `7815b1ed`), so every `R/` line below is also the current staging line.

## 1. KIT-313 as landed (merge `b51b7ba1`, code head A)

KIT-313 landed as its code half only: "Sections 5 (validation) and 3.6 (figures) are not done here" (`kit-313/outcome.md`). So the shipped rule is head A of KIT-313 5.1: the provisional defaults and an empty limits table. Head B (limits, per-omic share, floor, figures) is one later commit after the 5.2/5.4 runs, none of which has been sent.

| Item | Value at `b51b7ba1` | Where (`R/` at `b51b7ba1`) |
|---|---|---|
| Share (default, every omic) | **0.75**, provisional, "until the validation run of KIT-313 section 5 sets them" | `func_ruv_first_pass.R:20` (`RUV_FIRST_PASS_EARLIER_SHARE`), `:27-30` (`ruvFirstPassDefaults`: proteomics, dia_limpa, transcriptomics, lipidomics, metabolomics) |
| Floor | **0** (no floor) | `func_ruv_first_pass.R:27-30` |
| Injection into a live request | a `first_pass_nulls` request (limpa: control rule `first_pass_drop_top_25` or `first_pass_least_changed`) without a share gets the omic's default share and floor, unless an earlier-rule record replays; limpa's rule is renamed `first_pass_least_changed` | `func_ruv_first_pass.R:57-72`; called at `utils_workflow_operations.R:237`, `utils_workflow_execution.R:3416`, `utils_workflow_trx_declarations.R:1408` |
| Keep count | `min(tested, max(floor, keep))`; keep = `ceiling(share N)` (lipid, metab, classic, limpa) or `N - ceiling((1 - share) N)` (trx), tolerance 1e-9 | `func_ruv_first_pass.R:102-110`; rank rule `:119-125`; callers `func_omics_ruv_factors.R:53`, `func_prot_norm_optimization_helpers.R:1424`, `utils_workflow_dia_products.R:1659-1663`, `func_trx_ruv.R:293-304` |
| Estimator | transcriptomics **RUVs, groups as replicate sets** (`RUVSeq::RUVs(uq, controls, k, makeGroups(group))`); earlier rule RUVg. Every other omic **RUV-III**, groups as replicate sets (unchanged) | `func_trx_ruv.R:293-304` (method chosen by the share), `:377-381`; RUV-III labels at `utils_workflow_omics_declarations.R:1434, 1438`, `utils_workflow_dia_products.R:523, 526, 1758, 1818` |
| Statistic | first canonical correlation of centred W with the centred group indicators | `func_ruv_first_pass.R:157-164` |
| Limits table | **empty** (0 rows; columns `omic`, `estimator`, `samples_per_group`, `groups`, `k`, `warn_above`, `refuse_above`, `basis`, `setting_run`, `acceptance_run`, `warn_acceptance_outcome`, `refuse_acceptance_outcome`) | `func_ruv_first_pass.R:209-214` |
| Domain | **empty for both bounds**: a stratum is in a bound's domain only if that bound is set and its acceptance outcome is "accepted"; with no row every design is outside, so `refuse_above` is NA and **no refusal can occur**; the warning bound is the outside-domain reference | stratum rule `func_ruv_first_pass.R:225-234`; check `:268-307` (bound `:301-302`, outcome `:303-305`) |
| Outside-domain reference | 95th percentile (type 7) of the largest canonical correlation of 2,000 uniformly random k-dimensional subspaces with the design; seed 20261204, Mersenne-Twister / Inversion / Rejection; caller's `.Random.seed` restored (or removed if absent); returns 1 when `k + (g - 1) >= n` | `func_ruv_first_pass.R:168, 179-196` (restore `:184-189`) |
| Signal | warning class `ruv_factors_follow_groups_warning` (+ `ruv_warning`) when the value exceeds the warning bound; error `ruv_factors_follow_groups` only for outcome "refusal" (unreachable at head A) | `func_ruv_first_pass.R:319-336` |
| Where the check runs | only under `first_pass_nulls`, only at the current rule (VAL-592) | `utils_workflow_omics_declarations.R:1433-1439`, `utils_workflow_dia_products.R:521-527, 1755-1760`, `utils_workflow_trx_declarations.R:577-581` |

**VAL-555 / VAL-596 values (false refusals at most 5 % on the null simulator cells; warning marks at least 80 % detection and at most 10 % false alarms) do not enter any of the 19 rows at head A**: they decide which strata enter the table at head B. With the table empty no stratum is calibrated and no bound of those marks is in force. **VAL-592** (replay) does not enter either: counted cells are live runs, so `ruvFirstPassCurrent()` is TRUE (no replay option set) and the current rule applies; L0 can confirm this by the presence of `ruv_first_pass_control_share` in the record.

## 2. KIT-313 runs, dated (F1): no 5.4 run exists

`kit-313/runs.tsv` at `b51b7ba1` has 20 rows (branch `origin/kit-313` adds no record after `14d1d12c`). None is a section 5.4 public-set run, and the 5.1 public one-unit lifecycle (`quartet_batch`) was not sent. Two rows are simulator runs (5.1 lifecycle probe, instrument check only, no public set, no limit set): `47291586166` (read 2026-12-04, amendment A1 date) and `47294912374` (S4 re-send, read 2026-12-04, amendment A2 date). The other 17 rows are implementation test runs (new files, dependents, R CMD check), the last read on 2026-12-05 (`47473701627`, `47473699323`, `47481672651`, `47483692634`; outcome.md "Read (2026-12-05)"). **So no 0.9.2-code public-set result exists from KIT-313; every one of the 19 rows stays class `prediction` with an empty `run_id`.** The `<id>` of the Q4 text is filled accordingly (section 6).

## 3. Derivations

**D1. Controls at 0.75 equal the 0.9.1 controls in every route.** The rank rule at share 0.75 and floor 0 keeps `ceiling(0.75 N)` = the earlier `rank(p) > 0.25 N` (`func_ruv_first_pass.R:119-125`); the trx complement keeps `N - ceiling(0.25 N)` as before (`func_trx_ruv.R:300-302`). Evidence that ran: KIT-313 T2 (`tests/testthat/test-kit313-first-pass-cap-and-check.R:24, 44, 64, 102`: "the rank rule at the share 0.75 is the earlier rule bit for bit, with ties and missing p-values", classic, trx at N = 21,418 giving 16,063), passing on head in `47287498661` (240/0), `47466566587` (1073/0) and `47483692634` (250/0).

**D2. k is unchanged in every route.** Non-transcriptomics: the controls (D1) and the estimator are unchanged, so the k rule sees the same inputs. Transcriptomics: k is `num_sv_be` on the TMM logCPM with the groups and the request's seed (`utils_workflow_trx_declarations.R:507-514`); it reads neither the estimator nor the control identities, and the limit reads only the control count, which D1 keeps. The 0.9.1 aggregates agree: `groups_all_features` (all genes) and `first_pass_nulls` (75 %) had the same k on every trx set (qbal 8 and 8, `quartet_batch` 1 and 1, SEQC 4.5 (2 to 6) both, Schurch 7 and 7, draws 2 and 2, airway 3 and 3).

**D3. Non-transcriptomics rows: identical to 0.9.1.** Same controls (D1), same estimator (RUV-III), same k (D2), so the same W and the same DA. The joint check computes on W after it is estimated, uses its own fixed seed and restores the caller's random stream (`func_ruv_first_pass.R:184-190`), and only adds record fields; it cannot refuse at head A (empty table). Prediction: k, per-contrast call counts and every scored measure **equal** to the 0.9.1 `first_pass_nulls` cell unit by unit. This replaces r0.4's "k within 1" and the 5.4 non-inferiority guard (written for a share below 0.75, which did not ship). Not covered: the RUV step's own record and the step hashes after it, which gain the KIT-313 fields by design (as 4.1, M2). A difference is a finding with the hunk named (1.3 terminal rule). Rests on: run unit tests (T2; T5 and T12 for the other presets) and code reading; KIT-313's own public prediction P1 (the same claim on the public cells) is unrun. Conditional on S1 (the KIT-314 and KIT-316 merges must not reach this path) and on head B not landing before the freeze (S2-B).

**D4. Transcriptomics rows: one change, the estimator.** Same controls (D1) and k (D2); RUVg becomes RUVs with the groups as replicate sets.
- *Class (derived): completed in every unit.* RUVs at the same k on the same samples completed in every unit under `groups_all_features` in 0.9.1, with a control superset (all genes). RUVs refuses only when every group's runs are identical or when fewer than k factors come back (`func_trx_ruv.R:374-376, 383`); the number of factors it can return is bounded by the within-group residual rank (n - g), which depends on the samples and not on the control subset (16,063 or more genes, far above k).
- *Direction (inferred, not derived to a magnitude): the 0.9.1 collapse is reduced.* Mechanism: RUVg estimates the unwanted factors from the raw control expression, so with a control set that still holds many changed genes the leading factor is the group axis (R-02); RUVs estimates them from the within-group differences of the controls, so the group axis is removed before the estimation step. The 0.9.1 aggregates support this: RUVs with every gene as a control (more contaminated than the 75 % set) did not collapse on SEQC (19,280 calls), Quartet (qbal TPR 0.997, `quartet_batch` 0.836) or Schurch (TPR 0.825 full, 0.622 draws). The direction is stated per row against the 0.9.1 `first_pass_nulls` value (calls and TPR up, fold-change errors down, cross-batch Pearson up). It is an inference, not a theorem: W is still a projection of the control expression and can carry some group signal.
- *Magnitude: not predicted.* No simulator or public run of RUVs on first-pass controls exists: KIT-124's S3 arms 5 and 23 are RUVg (`kit-124/outcome.md:125`; KIT-124 rev1.4: "RUVg for arm 5"), and KIT-313 5.2 and 5.4 are unrun. The r0.4 lines (SEQC calls at least 10,000, ERCC TPR above 0.5, Schurch TPR at least 0.5 and wrong-sign at most 139, `quartet_batch` TPR at least 0.5, qbal at least 0.95) had no derivation and are **withdrawn as predictions**. The `groups_all_features` values are printed beside each row as reference only. Slot mark S2-M on each trx row.
- *Airway is the exception:* it did not collapse in 0.9.1 (5,025 calls against 5,038 for `groups_all_features`), so no direction is predicted; r0.4's `obs_091` "0.9.1 collapse (R-02)" was wrong and is corrected.

**D5. Refusal and warning.** Refusal `ruv_factors_follow_groups` is **impossible at head A** (no stratum, `refuse_above` NA; `func_ruv_first_pass.R:300, 303-305`). The warning `ruv_factors_follow_groups_warning` fires when the statistic exceeds the 95th-percentile random-subspace reference. Whether it fires on any public unit is **not predicted**: the statistic's value on these data is not derivable from the evidence, and the reference's false-alarm and detection rates (KIT-313 P6, P11) are unmeasured. A warning is a recorded class; it does not change the outcome or any number. At k = 0 the check records `no_factors` and cannot warn. (The reference reaches 1, so no warning is possible, only when k + g - 1 >= n; the trx residual limit k <= n - g - 1 excludes that in transcriptomics.)

## 4. The 19 rows, old to new (r0.4 TSV line)

| Line | Row | r0.4 prediction | r0.5 prediction | Basis |
|---|---|---|---|---|
| 5 | p15 DIA | completed (refusal possible in domain); k within 1 (3); TPR not lower by 0.05, FDP not higher by 0.05 than 0.9.1 | completed, no refusal possible, warning not predicted; **identical** to 0.9.1: k 3, 1,224 calls, FDP 0.417, TPR 0.966 | D1, D2, D3 |
| 11 | p15 DIA limpa | same as above (k 4) | identical: k 4, 1,622 calls, FDP 0.418, TPR 0.949 | D1-D3 |
| 17 | Cox | same (k 1) | identical: k 1, 2,899 calls, FDP 0.496, TPR 0.948 | D1-D3 |
| 23 | IonStar | same (k 1) | identical: k 1, E - A 561 calls, FDP 0.164, TPR 0.996 (ten-contrast medians 0.147, 0.936) | D1-D3 |
| 29 | TMT | same (k 4) | identical: k 4, 37 calls, FDP 0.054, TPR 0.875 | D1-D3 |
| 37 | Quartet qbal, qpair | completed; numeric repair: qbal TPR at least 0.95 (and the other sets' lines) | completed (derived); k 8 / per unit as 0.9.1 (derived); direction: qbal TPR above 0.864, calls above 10,507; qpair TPR above 0.00 to 0.30; magnitude not predicted | D1, D2, D4 |
| 42 | Quartet `quartet_batch` | completed; TPR median at least 0.5 | completed; k as 0.9.1; direction: calls above 246, TPR above 0.084, Pearson above 0.239; magnitude not predicted | D1, D2, D4 |
| 47 | airway | completed; "repair" | completed; k 3; direction not predicted (no 0.9.1 collapse); `obs_091` corrected | D1, D2, D4 |
| 52 | SEQC | completed; calls at least 10,000, ERCC TPR above 0.5 | completed; k per site as 0.9.1; direction: calls above 2.5, ERCC TPR above 0, ERCC null RMSE below 36.1, qPCR RMSD below 14.2; magnitude not predicted | D1, D2, D4 |
| 58 | Schurch | completed; TPR at least 0.5, wrong-sign at most 139 | completed; k 7 / 2; direction: full TPR above 0.140 and calls above 1,005, draws TPR above 0.200; wrong-sign and FDP not predicted | D1, D2, D4 |
| 63 | T-L4 A15, C0 | completed (refusal possible); k within 1; guard 0.05 | identical: k 2, TPR 0.867 (A15 77 calls) | D1-D3 |
| 71 | T-L4 C2 | same | identical: k 2, TPR 0.867 | D1-D3 |
| 79 | T-L4 H | same | identical: k 2, TPR 0.867, split pairs 0.893, 0.857, 0.877 | D1-D3 |
| 85 | ST002402 s0, s1, N1 | same; lipid false calls as 0.9.1 | identical: Pos s0 0 [0, 0], s1 0 [0, 0]; Neg 0 | D1-D3 |
| 91 | ST002402 s0, s1, N2 | same | identical: Pos s0 0 [0, 0], s1 0 [0, 17.8] | D1-D3 |
| 97 | ST002402 s2, s3, N1 | same | identical: Pos s2 0 [0, 6.2], s3 7 [0, 207]; Neg 0 | D1-D3 |
| 103 | ST002402 s2, s3, N2 | same | identical: Pos s2 0.5 [0, 80.7], s3 35 [0, 107] | D1-D3 |
| 109 | ST002402 full, N1 | same | identical: Pos 0 [0, 0] | D1-D3 |
| 115 | ST002402 full, N2 | same | identical: Pos 0 [0, 5] | D1-D3 |

In every row: `predicted_outcome` rewritten (no refusal possible at head A; warning not predicted), `basis`, `note`, `slot` rewritten; `pinned_r01` = "no (prediction text changed after the pin)"; `reason` gains the r0.5 S2 clause; `basis_class` stays `prediction`, `run_id` empty; `k_092`, `batch_declared`, `obs_091_run`, `changed_vs_r02` and `reason_r03` unchanged; `obs_091` changed in lines 37 (values) and 47 (correction). The basis_class counts of the table do not change (82 carried, 81 prediction, 1 reproduction).

## 5. What the rows rest on, and the marks

- Run evidence: KIT-313 unit tests T2, T5, T12 (runs above); the 0.9.1 counted aggregates (results audit tables).
- Code reading at `b51b7ba1` (section 1).
- **Unrun, marked:** the trx magnitudes (S2-M: KIT-313 5.2 RUVs arms and 5.4); KIT-313 P1 on the public cells (the public form of D3).
- **Conditions, marked:** S1 (the KIT-314 and KIT-316 merges, and anything else up to the release candidate, must not reach these paths: checked in the 10.1 extension at the freeze); **S2-B (new): KIT-313's head B precedes the freeze (coordinator ruling), and every one of the 19 rows is re-derived there**, with the rows resting on a KIT-313 5.4 run of the same units reclassed as reproductions (a share below 0.75 changes the control set in every omic and ends D3; a non-empty table makes refusal possible).

## 6. Q4 `<id>`

The Q4 text reads "KIT-313 5.4 run `<id>` if read before the freeze". At S2 (2026-12-05) no KIT-313 5.4 run exists or was read (section 2). Filled in the draft as: "KIT-313 5.4 run: none existed or was read at the S2 re-derivation (2026-12-05); a run read before the freeze is named here by an amendment commit". The accepted clause is unchanged in meaning.

## 7. The KIT-313 fields of `K317_RECORD_FIELDS` against the landed record writer

`K317_RECORD_FIELDS` (`kit-317-harness` `091045462`, `docs/qa/workflow-execution/kit/kit-317/harness/k317-harness-lib.R:104-108`) holds eight KIT-313 names: `ruv_first_pass_control_share`, `ruv_first_pass_control_min`, `ruv_first_pass_estimator`, `ruv_design_correlation`, `ruv_design_correlation_bound`, `ruv_design_correlation_outcome`, `ruv_design_correlation_warning_domain`, `ruv_design_correlation_refusal_domain`. `k317RecField` (`:112-121`; presence per field `:197`) looks in `steps[].outcomes` (last step first), then the record's top level, then the runner's record.

The landed writer: `ruvFirstPassRecordFields` (`R/func_ruv_first_pass.R:345-348`) = `ruv_first_pass_control_share`, `ruv_first_pass_control_min`, `ruv_first_pass_estimator`, `ruv_first_pass_variant`, plus the check's fields (`:269-273`, names by `ruvDesignCorrelationFieldNames`, `:418`): `ruv_design_correlation`, `_bound`, `_refuse_bound`, `_outcome`, `_warning_domain`, `_refusal_domain`, `_groups`, `_samples_per_group`, `ruv_design_se_inflation`.

| Route | How the fields reach `steps[].outcomes` | The eight names found by `k317RecField` |
|---|---|---|
| classic and DIA normalisation (p15 DIA, Cox, IonStar, TMT) | flat: `outcomes[names(result$ruv_first_pass)] <- ...` (`R/utils_workflow_analysis_record.R:202`) | all eight: **confirmed** |
| DIA limpa | flat (`R/utils_workflow_analysis_record.R:233`) | all eight: **confirmed** |
| transcriptomics | flat in the step's outcomes (`R/utils_workflow_trx_declarations.R:608-609`) | all eight: **confirmed** |
| lipidomics, metabolomics (two assays) | share and floor flat; the check fields only as `<field>_per_assay` (`R/utils_workflow_omics_declarations.R:2344-2350`); the estimator is written only inside the saved factors, not to the outcomes | share and min found; **`ruv_first_pass_estimator` and the five `ruv_design_correlation*` names NOT found** |

So the list is confirmed for proteomics, limpa and transcriptomics, and **does not match the landed writer for lipidomics and metabolomics** (6 of 8 names absent under these spellings). Separately, `record_fields_all_present` (`k317-harness-lib.R:213`) is `all(present)` over all 14 names for every cell, while the KIT-313 names exist under `first_pass_nulls` only (N-09), KIT-312's under a held list and KIT-314's under the batch options; as written it is FALSE for every cell. Neither is a prediction matter; both are harness hand-offs, routed by the coordinator with the S3 re-pin (not changed here). The six extra writer fields are not in the list; their absence from the presence check is not an error.

**Spec for the harness change (S3 re-pin):**
1. *Lipidomics and metabolomics names.* For a `lipid_canonical` or `metab_lc` cell, `ruv_design_correlation`, `ruv_design_correlation_bound`, `ruv_design_correlation_outcome`, `ruv_design_correlation_warning_domain` and `ruv_design_correlation_refusal_domain` count as present when `<field>_per_assay` is in the step's outcomes (a list by assay; present = every assay of the step has a non-NULL entry; `R/utils_workflow_omics_declarations.R:2347-2349`). `ruv_first_pass_control_share` and `ruv_first_pass_control_min` are read flat, as now. `ruv_first_pass_estimator` is **not written** to these outcomes at `b51b7ba1` (only inside the saved factors' `ruv_first_pass`, `:1437-1438`); the harness reports it `not_written` for these routes (a label, not FALSE). No package change is proposed.
2. *Presence per option.* `record_fields_all_present` is evaluated over the fields the cell's option writes, not all 14: the eight KIT-313 names for `first_pass_nulls` only; the four KIT-312 names (`ruv_control_count_kept_by_exemption`, `protected_kept_sha256`, `ruv_controls_removed`, `ruv_controls_removed_sha256`) for `supplied_controls` only, with the exemption count required only where a held list kept a control the filters would remove (trx: `R/utils_workflow_trx_declarations.R:602-603`; the other routes' conditions to be confirmed against KIT-312's writer at the re-pin); the two KIT-314 names (`ruv_batch_column`, `ruv_batch_levels`) for the batch options only (names confirmed at S3). For any other option the value is `not_applicable`. The per-field `has_*` columns stay as they are.
3. *Fixtures.* One known-answer test per rule: a two-assay lipid `first_pass_nulls` record with `_per_assay` fields reads present (estimator `not_written`); a `none` cell reads `not_applicable`; a proteomics `first_pass_nulls` record missing one flat field reads FALSE.

## 8. Consequence for 8.1 (d), (g) and (j) (T-04): applied by coordinator ruling

At head A the `call_counts` of the transcriptomics `first_pass_nulls` pairs are expected to differ (D4) and those of the non-transcriptomics pairs are predicted **equal** (D3). Ruling (2026-12-05): at the S3 re-pin the maps drop `call_counts` for the transcriptomics `first_pass_nulls` pairs only and keep it for the non-transcriptomics pairs, so L0 tests D3 blind. 8.1 (d), (g) and (j) are edited accordingly; a non-equal count on a non-transcriptomics pair is a finding against D3 under 1.3, and its row becomes a reproduction carrying the L0 run id under 8.1 (f).

## 9. Head-B re-derivation (2026-12-06; text and derivation only, nothing run, nothing in the package changed)

Read: `git show` of `origin/kit-313-validation` at `754e59449` (`R/func_ruv_first_pass.R`, `R/func_trx_ruv.R`, `R/utils_workflow_trx_declarations.R`, `docs/qa/workflow-execution/kit/kit-313/predictions.md` HB1 to HB6); `origin/kit-313-public` (`kit-313-public/runs.tsv`, F6.12 to F6.14); ledger VAL-640 to VAL-652; `tickets/kit/KIT-313.md` sections 5 and 11; `AUDIT-KIT-313-public-results-20261206.md` with Addendum 1; the 0.9.1 baseline store `origin/kit-317-baseline-091`; the `results` artifacts of the thirteen 5.4 requests that carry a result of record (47506194696, 47506197147, 47506199336, 47506203877, 47529687319, 47506209020, 47506211538, 47506213895, 47506216101, 47506218328, 47538482973, 47538486192, 47538489212), downloaded with `gh run download` into scratch and read for `ruv-check.json`, `da-counts.tsv` and `metrics.tsv` only. Not opened: `data/benchmark/`, any `console.log` or job log. Branch tip `a644d0d50` (a merge of staging) differs from `754e59449` in `R/func_trx_ruv.R` only, which no row reads beyond the estimator lines; `R/func_ruv_first_pass.R` is identical.

### 9.1 What head B changed against head A (section 1 table)

| Item | Head A (`b51b7ba1`) | Head B (`f2942d43b`; lines at `754e59449`) |
|---|---|---|
| Share | 0.75, provisional | 0.75, confirmed (selection a6fb38f4; VAL-641/642; VAL-643 (2)) (`R/func_ruv_first_pass.R:28-31`) |
| Floor | 0 everywhere | 20 proteomics, 0 DIA with limpa, 0 transcriptomics, 20 lipidomics, 20 metabolomics (`:28-31`); never binds in a 5.4 cell (smallest tested count 134 lipid/metab, 4,633 proteomics) |
| Limits table | empty (`:209-214`) | 32 rows, 29 accepted, 3 rejected (`:221-261`); `max_samples_per_group` = 3 on the transcriptomics 3 x 2 k 2 row (`:254`, VAL-644 (2)) |
| Domain | empty: no refusal possible | per design: groups equal, k equal, smallest group at least the row's and at most its maximum (`:272-284`); refusal when the statistic exceeds `refuse_above` (`:345-355`); no warning domain anywhere, the warning stays the outside-domain reference capped at `refuse_above` |
| Signal | refusal unreachable | `ruv_factors_follow_groups` classed error (`:369-386`); refusal help text confirmed (VAL-651 (1)) |
| 3.6 figures | not done | non-trx omics keep head-A figures, trx uses arm-31 figures (VAL-648 (2)); GUI text, enters no row |
| Estimator, controls, k | RUVs (trx), RUV-III; 75 % | unchanged (`git diff 39a84f881 f2942d43b -- R/` lists three files, none of which computes controls, W or k) |

D1 to D3 stand and are now observed: in every non-transcriptomics request of 5.4 the in-run s075 cell equals the counted first-pass cell (audit P1, 0 differences) and k equals the 0.9.1 k in every transcriptomics unit that ran (da-counts compared unit by unit: 0 differences in k). D4's class (completed) fails for 9 `quartet_batch` units (9.3); its direction holds and is measured (9.2). D5's "no refusal possible" holds only for units outside the accepted strata.

### 9.2 Measured values the reproduction rows quote (s075 cells; 0.9.1 first_pass in brackets)

SEQC (47529687319): median A-B calls over 6 sites 19,430.5 (2.5); A-C 13,707.5, C-D 17,994, D-B 16,677; ERCC TPR median 0.9805 (0); `qpcr_rmsd_centred` 1.264 (14.2). Schurch (47506209020): full TPR 0.895 (0.140), calls 5,132 (1,005), wrong-sign calls 45, FDP 0.068; draws median TPR 0.694 (0.200), median calls 3,562.5. `quartet_batch` (47506203877): median TPR 0.836 over 21 units (0.084); 0.800 over the 12 units not refused at head B (derived); median calls 7,132 (246); median cross-batch Pearson 0.759 (0.239). `qbal` (47538482973, 47538486192, 47538489212): TPR 0.9984 (0.864), calls 16,979 (10,507), FDP not applicable. Non-transcriptomics: equal to 0.9.1, so the 0.9.1 values in the TSV are the 5.4 values.

### 9.3 Domain and refusal derivation (per unit; the statistic is the 5.4 record's, the bound is the head-B table's)

Method: for each `first_pass_nulls_s075` cell, read `ruv-check.json` (groups, smallest group, statistic) and k from the cell's `da-counts.tsv`; apply the lookup of `ruvDesignCorrelationStratum` (`:272-284`) to the 29 accepted rows (parsed from `:229-260`); refuse when the statistic exceeds the row's `refuse_above`. Head A recorded the statistic with an empty table, so the statistic is the one head B would compute (same code, 9.1).

| Set (run) | groups x smallest group | k | statistic range | head-B status |
|---|---|---|---|---|
| p15 DIA (47506194696) | 4 x 4 | 3 | 0.301 | outside (4-group proteomics row is k 1) |
| p15 limpa (47506197147) | 4 x 4 | 4 | 0.116 | outside |
| TMT (47506199336) | 5 x 10 | 4 | 0.003 | outside |
| `qbal` (47538482973) | 2 x 63 | 8 | 0.101 | outside |
| `quartet_batch` (47506203877), 21 units | 2 x 3 | 0 (2), 1 (9), 2 (9), 3 (1) | 0.004 to 0.287 | 3 outside (R_ILM_L4_B2, R_ILM_L8_B1 k 0; R_ILM_L5_B3 k 3); 9 inside below the bound; **9 refused**: P_BGI_L6_B1 0.281, P_ILM_L1_B1 0.105, P_ILM_L2_B1 0.112, P_ILM_L6_B1 0.287, P_ILM_L8_B1 0.281, R_BGI_L6_B1 0.149, R_ILM_L2_B1 0.109, R_ILM_L4_B1 0.148, R_ILM_L4_B3 0.162 |
| SEQC (47529687319), 6 sites | 4 x 4 | 2 to 6 | 0.393 to 0.670 | outside (4-group trx row is k 1) |
| Schurch full / 10 draws (47506209020) | 2 x 42 / 2 x 6 | 7 / 2 or 3 | 0.633 / 0.303 to 0.556 | outside (no k 7; at 6 per group k 3 is the rejected row, k 2 has no row) |
| T-L4 A15, C0, C2, H (47506211538, 47506216101, 47506213895), 41 units | 4 x 45, 12, 12, 21 | 1 to 4 | 0.052 to 0.523 | 19 units with k 2 inside the metabolomics 3 x 4 k 2 stratum (bound 0.5968), largest statistic 0.423: none refused; 22 outside |
| ST002402 s2, s3 N1 (47506218328), 40 assay-cells | 2 x 6 | per assay | 0.025 to 0.840 | outside (no accepted lipidomics row at 6 per group); outcomes: no_factors 10, below_bound 22, warning 8 (all s3) |

Warnings (class only, no outcome change) recorded in 5.4 and unchanged at head B: Schurch full (0.633), T-L4 H06b (0.423, inside, bound = reference) and H07b (0.482, outside), ST002402 s3 (8 assay-cells).

### 9.4 Units not in 5.4, from the 0.9.1 baseline store (`kit-317-baseline-091`, `da-counts.tsv`, `records-summary.tsv`)

Group counts below are inferred from the number of contrasts and samples retained, not read from a design table. Cox (47262590376): 6 samples, 1 contrast, k 1: 2 x 3, **inside** proteomics 3 x 2 k 1 (bound 0.1016). IonStar (47262590376): 20 samples, 10 contrasts, k 1: 5 groups, **outside** (no 5-group stratum). Airway (47175260779): 8 samples, 1 contrast, k 3: 2 x 4, **outside**. `qpair` x12 (47175248968): 6 samples, 1 contrast: 2 x 3; 11 units k 2 **inside** transcriptomics 3 x 2 k 2 (bound 0.0845, max 3 per group), cross_laboratory-D5 k 0 outside. ST002402 s0, s1: 12 samples, 1 contrast, as s2 and s3 (outside); lipid_full (47175302885): 64 samples, 1 contrast, per-assay k 2,1 (N1 sp1), 3,1 (N1 sp2 to sp5), 4,2 (N2, all five): assays with k 2 **inside** lipidomics 12 x 2 k 2 (bound 0.0841) if the groups have at least 12 each (32 per group assumed). **Cox, `qpair` (k 2 units) and lipid_full (N1 sp1, N2 all splits) ship as predictions with "refusal possible inside the calibrated domain; statistic not yet observed" (coordinator ruling); the outcome class is observed at L0 for Cox only, else first in the counted run; the statistic is not read at L0 (text audit H-03, KIT-317 r0.5).**

### 9.5 Row classes after head B (coordinator rulings 2026-12-06)

Reproduction (9): p15 DIA, p15 limpa, TMT, SEQC, Schurch, T-L4 A15/C0, T-L4 C2, T-L4 H, ST002402 s2 and s3 N1. Prediction (10): `quartet_batch` (12 completing units' values measured in run 47506203877; the 9 refusals derived through the unchanged lookup; outcome class observed at L0 on one unit (`l0-quartet-batch-refusal`, KIT-317 r0.5 H-03); a reproduction would need the outcome observed at that code), Quartet `qbal`/`qpair` (mixed row; qbal cited as measured), Cox, IonStar, airway, ST002402 s0/s1 N1, s0/s1 N2, s2/s3 N2, lipid_full N1, lipid_full N2. The 4.1 table read 82 carried, 72 prediction, 10 reproduction after S2; with the ten KIT-318 rows (carried to changed, class prediction, KIT-317 r0.5 H-01) it reads 72 carried, 82 prediction, 10 reproduction (the SEQC `supplied_controls` row of 4.0 is the tenth reproduction). `r0.5-S2-rows.tsv` sha256 `ab0e6873c5ec97f7038b6dd6af36c3667a2197bd71718fda4cd8031e9580d256`.
