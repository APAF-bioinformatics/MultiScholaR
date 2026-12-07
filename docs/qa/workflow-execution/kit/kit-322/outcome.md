# KIT-322 outcome (implementer report, r0.3 with VAL-700 R1 to R3, N1(c))

Branch `kit-322`. Commits: A `73e833347` (tests and helper only, fail-first base), B `ac31518b4` (code, man, NEWS, t12b.R),
C `6763b26f5` (T12b script masks the recorded `output_file`), D `aeb1c3060` (T7, T7b, T11 added; helper gains `cleanup_list`).
Base for the second pair: `243828f3a` on branch `kit-322-base2` (A plus the new tests, no code). Package code at D equals B.
Not merged. No ledger rows written. Panel, record and NEWS wording is DRAFT for the owner's wording pass.

## Runs (job seconds summed over finished jobs; core-h = seconds x 4 / 3600)

| run | what | seconds | core-h |
|---|---|---|---|
| 47746036743 | new tests, A against B | 1349 | 1.50 |
| 47746039968 | T12b first run (chain and 3 GUI lanes) | 1685 | 1.87 |
| 47748554964 | dependents (80 files, base `3362ebe0f` vs B), R CMD check both | 32490 | 36.10 |
| 47749775803 | T12b chain re-run (VAL-54 mechanics 1 of 3) | 867 | 0.96 |
| 47751910454 | T7, T7b, T11 added: base `243828f3a` vs D | 1709 | 1.90 |
| 47758649366 | CORRECTION pair (audit F1, F3): base `c309e1476` vs `a08407f77` | 1684 | 1.87 |
| total | first pass 42.33 (inside 56); with the correction pass 44.20 (correction 1.87 of 7) | 39784 | 44.20 |

Module CI runs started by pushes and cancelled: 47745929674, 47749702062, 47751825259, 47751817287. None on run-tests pushes.
Pair 2 is classed as first-pass completion (required tests added, no failed result); the audit F1 repair is the one correction pass (run 47758649366). `runs.tsv` in this folder records the runs.

## Results

- Fail-first, pair 1 (47746036743): base 25 passed / 22 failed / 7 errors; head 110 / 0 / 0.
- Pair 2 (47751910454): base 34 / 22 / 10; head 136 / 0 / 0. T7, T7b, T11 error on base only at the first reference to the new
  constants (`RUV_TRANSLATION_RECORD_FIELDS`, `RUV_CONTROL_NOT_FOUND_REASONS`); the count assertions before that point pass on base.
  The ticket asks T7 to pass on both builds; it cannot, because it names the head-only constants. Its DIA counts (control_count 6,
  unmatched "PG99", no map) are met on base up to that line.
- Dependents (47748554964): 80 files, all verdict `same`. Totals identical on both builds: 17856 passed, 592 failed, 3 errors
  (pre-existing: test-prot-norm-core.R 387 failures, test-omic-da-module.R 194, test-omic-design-module.R 6, test-workflow-gui-diagnostic.R 3 errors,
  test-dia-limpa-ruv-rules.R 1, test-kit127-omics-ruv-factors.R 1, test-prot-04b-design-server-shared.R 1, test-workflow-operation-registry.R 2),
  each identical base against head. Not touched by this diff; the diff reaches them only through shared RUV helpers that return their input
  without a map.
- R CMD check (install, build, check both sides): exit 0 each; 0 errors, 3 warnings, 3 notes; the six findings are identical on base and head.
- T12b (N1(c)): chain digests (`total`, `initial`, fixture, cleaned, intensity, replicate, provenance, configs, run, final) all equal
  base against head (47749775803). The first run differed only in `chain/configs` and `chain/total` because the replicate filter's recorded
  config holds an absolute temp `output_file`; this was a script masking defect (no code change), fixed in C and re-sent as VAL-54 mechanics
  1 of 3. The three GUI lanes `prot_lfq`, `prot_lfq_fragpipe`, `prot_tmt` are identical base against head at every step (47746039968).
- Not covered: the limpa half of T7 (limpa keeps its key and has no map by construction; its existing tests are in the dependents list, same).
  T11 is built as the earlier-record shape (clean-up request without the list, later steps with it), run through the chain; it is not
  a replay through the record replayer. The ticket's lipid and transcriptomics record check is the structural
  `RUV_TRANSLATION_RECORD_FIELDS` not in `RUV_DESIGN_RECORD_FIELDS`.

## Merged field types (KIT-317 harness reads a named list of integer counts)

- `ruv_control_list_translated`: integer scalar.
- `ruv_control_list_not_found_reasons`: named list of 5 integer scalars; names, in order, `removed_by_a_step`, `in_a_group_only`,
  `merged_not_all_listed`, `dropped_by_cleanup`, `not_in_table` (= `RUV_CONTROL_NOT_FOUND_REASONS`, character).
- `ruv_control_rows_left_out_merged`: integer scalar. `ruv_control_rows_left_out_were_controls`: integer scalar.
- Written only when the clean-up's map was in force. `ruv_control_list_count` is integer (14L on the T1 list).
(pinned by T7b)

## Owed ledger rows (coordinator numbers them)

1. Plan-audit and implementation rows for KIT-322 (VAL-697 to VAL-700 carried out).
2. KIT-317 amendment: harness reads the four new fields above (types above).
3. VAL-410 B2 table: `ruv_controls_removed` now holds table-spelling ids on the translated path; no-list path unchanged (T12a, T12b).
4. Methods ledger: merged-row rule (every contributing original listed), E6 exact set match, five reasons.
5. Instrument-defect log: T12b mask of `output_file` (VAL-54, 1 of 3).

## Correction pass (audit AUDIT-KIT-322-impl-20261207, F1, F2, F3)

- F1 repaired in `R/utils_workflow_dia_products.R` (`without_controls`): without a key map the listed entries are passed to
  `dropProtSuppliedControls` as before KIT-322; with a map the control rows in table spelling. T7c added: a listed DIA protein with no
  value in any sample is absent from the final `protein_id_table` and quant table (holds on both builds).
- F3 added: T9b (D5 and D8 take `match_ids`, `ruvDiagnosticsActionDisplay` and `computeWorkflowDiaRuvDiagnosticsAction` pass them; the
  listed list keeps count and sha256), T13b (a list of groups only is not refused; merged rows counted once every group is listed:
  translated 5, left out 0, control count 3, `ruv_controls_removed` = P11111, P24242, P77777), T14 (the record write path,
  `workflowRecordStepOutcomes`, copies the four fields).
- Correction pair 47758649366: head 154 passed / 0 / 0; base (tests only) 37 / 22 / 13.
- F5: the two panel lines (`result_list_controls` number, `result_list_merged` shown only with left-out rows) are left as they are and
  go to the owner's wording pass.

## F2 amendments

- Base outcomes in the fail-first runs (corrected): T7, T7b, T11, T12a, U2 (the T2 guard) and T9 also fail or error on base, T12a and U2
  after passing assertions that do not name head-only objects (they error on `RUV_TRANSLATION_RECORD_FIELDS`); T9 errors on the missing
  function `diaRuvDiagnosticsMatchIds`. Ticket section 8.1 predicted them to pass on both builds; the cause is the new constants and function
  they name, not a behaviour change.
- T12b hashes (47749775803, equal base and head): chain total `5a6bd11b408028b0101a6862b25def64bec23d5a5b81d6d8a58d38e6c2c1613e`;
  lane digests (47746039968, equal): see `t12b.tsv` in that run's results (prot_lfq `1e7b5c1d`, prot_lfq_fragpipe `33a8d19f`,
  prot_tmt `d0fedb6f`, as read by the audit).
- Spectronaut: the generic reader renames `PG.ProteinGroups` to `Protein.Ids` (`R/func_prot_import_readers.R:538`), so its key is
  `Protein.Ids` and it takes the rewriting branch: in scope. Read from code; no Spectronaut run was made.
- Contaminant-only groups: the map holds `NA` for them (`REV__P99999;CON__Q00001` in T1); an entry naming one is `dropped_by_cleanup`.
- Fixture counts as shipped (T1): 14 listed; 8 found (4 translated, 4 direct); 6 not found (1 `removed_by_a_step`, 1 `in_a_group_only`,
  2 `merged_not_all_listed`, 1 `dropped_by_cleanup`, 1 `not_in_table`); 7 control rows; 2 merged rows left out, 1 of them a control
  before the ticket.
- Dependents the diff does not reach by name (none of the changed functions or constants appears in the file; they reach changed code only
  through shared helpers that return their input without a map; verdict `same` on all): test-dia-baseline-compatibility.R, test-general-filemgmt-config-contracts.R, test-general-filemgmt-update-missing-value-shared.R, test-integration-input-lipid-metab.R, test-kit127-omics-ruv-factors.R, test-kit196-da-no-value-features.R, test-kit224-ruv-feature-levels.R, test-kit243-summary-current-outputs.R, test-kit255-omics-correlation-assays.R, test-kit263-prot-study-parameters-sections.R, test-kit303-dia-store.R, test-kit312-trx-controls-removed.R, test-kit313-first-pass-cap-and-check.R, test-kit313-replay-091-records.R, test-kit314-batch-audit.R, test-kit314-batch-classic.R, test-kit314-batch-limpa.R, test-kit314-batch-omics.R, test-kit314-batch-trx.R, test-ondisk-f02-request-path.R, test-ondisk-f02-supplied-list-transport.R, test-prot-02d-qc-protein-intensity-shared.R, test-prot-02h-qc-protein-replicate-shared.R, test-prot-02-qc-filtering.R, test-prot-s4-qc-direct-shared.R, test-ruv-control-anova-grouping.R, test-workflow-checkpoint-dia-state.R, test-workflow-dia-products.R, test-workflow-gui-capacity-verifier.R, test-workflow-gui-diagnostic.R, test-workflow-gui-memory-repairs.R, test-workflow-native-session.R, test-workflow-partitions.R.
