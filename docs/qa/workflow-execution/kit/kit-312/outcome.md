# KIT-312 outcome (implementer's final; the coordinator writes the ledger)

Final state: correction-2 run 47335503003 clean (head 1248/0; the correction-pass file 44/0/0, fixed from 4/6/3).

Branch kit-312, head 0507706c2 (merges kit-312-protfilt and kit-312-gui; base staging 2d31cd496, whose R/ and tests/ equal 1043dd58 = tag v0.9.1 code).
Not done here: the SEQC probe (branch kit-312-probe, folder probe/, another implementer).

## What the head does
- Section A/B (earlier commits): protected variants of the lipid/metab intensity filter, the transcriptomics expression filter, the DIA peptide intensity and replicate filters and the protein missingness and replicate filters (all of DIA, TMT, LFQ); the RUV-step consistency rule (protected list = supplied list, classed refusal otherwise); removal of the supplied controls at the end of the RUV step in every omic; limpa: RUV-step removal and consistency only (no in-scope filter).
- Section C (earlier commits): the list is typed once, in the design tab of both design UIs, saved on the bus (`ruv_control_list`), compared by KIT-247's re-save rule, shown read only in the normalisation tab.
- Item 2 (15aab13b5): the QC modules pass the bus list as `protected_features`. The four proteomics modules (peptide intensity, peptide replicate, protein intensity, protein replicate), managed route and in-process route, through `qcWithBusControls`. The shared lipid/metab intensity tab and the transcriptomics expression-filter tab did NOT pass it either (only the step builders accepted it); they now do (`qcBusControls`). With no list the request is the request it was (E1 of KIT-251 still expects the identical parameter list).
- Item 3 (8b788ca51): every in-scope filter records the controls it kept although they failed its own rule, in the state's args (`qc_protected_kept`, by operation). The record carries per filter step `protected_kept` (count), `protected_kept_sha256`, `kept_complete`, `kept_incomplete`; the RUV step carries `ruv_control_count_kept_by_exemption` (one count over every filter) in its product value (so the GUI result line, which already read that name, now has it: lipid/metab and classic proteomics) and in its record outcomes; the RUV summary has one row and, when the count is above 0, one methods sentence ("n supplied controls were kept through the quality filters, which would otherwise have removed them."; draft for the owner's wording). Nothing is written for a run without a list.

## Definitions and deviations to decide or read (plain)
1. "Kept" means: failed the filter's own rule, was rescued by the exemption, and was not removed by a later rule (a gene still goes at zero variance). A control with no value anywhere is not counted (it is not exempt).
2. `kept_complete` / `kept_incomplete`: complete = a value in every design sample at that filter. The peptide-level filters (DIA peptide intensity, peptide replicate) cannot tell a protein's completeness (the replicate filter reads no quantities): there `protected_kept` counts the controls with at least one rescued peptide and the two complete fields are NA. This differs from the ticket's reading of the fields for those two steps.
3. The transcriptomics result panel (`trxRuvDesignResult`) shows no supplied-list line today, so the trx RUV count reaches the record only, not the panel. limpa: not wired (no in-scope filter, no list line in its panel).
4. The note is held in `object@args[[qc_protected_kept]]`; the filter helpers carry it as an attribute `kept_by_exemption` on their return value. Existing KIT-312 helper tests that compared a protected result with the plain one now strip that attribute (`k312NoKept`).
5. Counterfactual is computed where the filter already holds the pre-exemption decision (no second kernel run): the mask before `|` in omicsIntensityFilterKeep and trxExpressionFilter, `proteins_to_remove` and the bind in the two protein helpers, `feature_passes` / `feature_retained` before the exemption in the two peptide kernels.

## Tests (how they fail on base)
- test-kit312-supplied-controls-qc-exempt.R (R1 to R4 added, assertions added to the saved-state tests): the note, its helpers and the record fields are absent on base (errors by name).
- test-kit312-qc-modules-control-list.R: the helpers are absent on base and the modules' requests carry no `protected_features` (by value). Mechanism per module: managed apply recorded, in-process step parameters captured, lipid/metab step captured, trx runner argument captured.
- None of these has run on the final code yet (see runs).

## Runs (run id and what was read: runs.tsv has the earlier ones)
- 47301450631 k312-merged-dependents-1: base staging 2d31cd496 against head 0507706c2, 136 files, predictions committed first (predictions.md, "k312-merged-dependents-1"). Result: new-failure 0; the nine message-changed, the count-changed and the fixed file are classified below (all predicted or pre-existing).
- 47301522744 k312-check-1 (R CMD check): base and head 0 errors, 3 warnings, 3 notes, the same 6 findings, none only on head; clean.
- 47319582350 k312-correction-1 (de71c0cda against b89778cac, 19 files): sent after the correction pass; not clean (K3 test defect, kit247 timeout), repaired in correction-2.
Earlier runs are in runs.tsv (tidied: one row per run, the two GUI dispatcher ids corrected to 47287142433 and 47296016146).

## Departure classification of 47301450631 (read from compare-failures.txt)
- test-dia-limpa-ruv-rules (count-changed): 12 new passing KIT-312 tests; the M29 digest failure is on base and head.
- Four test-gui-entry files (message-changed): the predicted stored-fixture drift (accepted until VAL-410).
- test-kit129-run-path and test-trx-ruv-designs: the same stale trx corpus manifest sha failure on base and head; more instances from the added KIT-312 calls.
- test-prot-norm-core and test-workflow-saved-da: the same limpa tests fail on base; head adds frozen provenance and record digest mismatches from the single replay-marker row (ticket section 7; missing from my amendment; accepted until VAL-410).
- test-workflow-omics-binding-steps: the same stale snapshot failure on base and head.
- test-kit247-design-resave: fixed. The three KIT-312 files: only-on-head, all pass.
No finding.

## Correction pass (VAL-560 A, trx line, legacy route), commit de71c0cda
- (a) `omicNormRuvMarkTable(..., controls)`: with a supplied list held on the bus, `supplied_controls` is the selection wherever the table offers it and is open, in every omic; no list leaves the default. Lipid/metab: the shipped app does not show the declared panel for them (VAL-561), so there the pre-selection applies only where the panel is shown (test features on).
- (b) The trx result panel now carries the list line: `trxRuvDesignResult` builds the `control_list` (listed, unmatched, kept) for the supplied-list design; the trx RUVs step's outcomes carry `ruv_control_count_kept_by_exemption` (from `qc_protected_kept` in the state's args). The kernel's new outcome field is not run by a test here (no trx RUVs run fixture in the KIT-312 files); the panel function is tested by value.
- (c) Legacy lipid/metab RUV route (Skip/Automatic/Manual): chosen `assertRuvProtectedListMatches(protected, NULL)` at the start of the kernel, not removal of the held list's controls. Reason: ticket section 3.4 refuses a protected list under any other design, and removal would silently change legacy results. A state without a list is untouched (guard test; an earlier-rule record, `ruv_supplied_controls = "tested"`, is not checked).
- Tests: test-kit312-correction-pass.R (K1, K2, K3). Fail-first: K1 errors on base (no `controls` argument), K2 has no `control_list` on base, K3 has no refusal on base. K3 runs the kernel directly on a stub state (refusal is first in the kernel); the end-to-end legacy lipid/metab run is not exercised by a new test.

## Correction pass, second part (coordinator's budget decision)
- Run 47319582350 problem 1 was a test defect (K3's `local_options` stayed in force for the second binding), not an ordering defect: the refusal is the first statement of the legacy kernel. Fixed with `with_options`.
- Skip: a lipid/metab run with RUV skipped never reaches the RUV kernel. `omicsAssertNoProtectedListWithoutRuv` (R/utils_workflow_omics_actions.R) refuses a held protected list there with the same class and hint: in `runWorkflowOmicsManagedNormalisation` before `runner$run` (reads only the head state's stored args through `readWorkflowOmicsMetadata`) and in `runWorkflowOmicsInProcessNormalisation` after the head state is read. I found no other Skip hand-off to DA in the lipid/metab code (no request or replay path carries a Skip mode); a replay of recorded steps has no RUV step to attach it to. Tests K4 (helper, managed, in-process; the no-list managed Skip starts its steps).
- Run 47335503003 (correction-2) against branch kit-312-basefile 861dbaab6; kit247 at 90 minutes (VAL-54 re-send 1 of 3, instrument defect). Result: clean (see runs.tsv).

## Open
- Nothing from the implementer. Open for the audit: owner's wording of the new record texts, NEWS lines, trx RUVs kept-count outcome not run by a test, no end-to-end legacy lipid/metab run test.
- The implementation audit (N-01..N-04, plus the points above); the session-restore gap for lipid/metab/trx (bus list not persisted) recorded earlier.
- NEWS lines (draft exists from earlier commits); owner's wording of the new record texts.
- T6b (stored 0.9.1 record replay by the runner) and the SEQC probe are not in this implementer's scope.

## Spend
spend.tsv: job minutes x 4 / 60 per job, from `gh run view --json jobs`, for every run in runs.tsv (376.7 core-h; the two correction runs 44.9).

## Draft ledger rows (the coordinator writes the real ones)
- VAL-___ (engineering) The QC modules of every omic read the design tab's list from the bus; the shared lipid/metab tab and the transcriptomics tab did not pass it before and now do. | coordinator | implemented; KIT-312.
- VAL-___ (engineering) "Kept by exemption" = failed the filter's own rule and was kept; counted per filter step, with complete / incomplete controls apart; peptide-level filters report NA for completeness. | coordinator | implemented; KIT-312.
- REC-___ new outcome fields `protected_kept`, `protected_kept_sha256`, `kept_complete`, `kept_incomplete` (filter steps) and `ruv_control_count_kept_by_exemption` (RUV step); one row and one methods sentence in the RUV summary; extends REC-046. | coordinator.
- VAL-___ (engineering) Stored gui-entry fixture drift accepted until the VAL-410 re-record. | already decided.
- VAL-___ (engineering, VAL-560 A) While a supplied list is held on the bus, the normalisation tab pre-selects supplied_controls in every omic that offers it; lipid/metab only where the declared panel is shown (VAL-561). | coordinator | implemented; KIT-312.
- VAL-___ (engineering) The legacy lipid/metab RUV route refuses a held protected list (assertRuvProtectedListMatches), per ticket section 3.4; removal of the controls was not chosen as it would change legacy results. | coordinator | implemented; KIT-312.

## Repair pass after the implementation audit (AUDIT-KIT-312-impl-20261205), coordinator's budget decision (60 core-h)
- I-01 (High): the trx readers after the RUVs step drop the removed controls: the RUVIII export (`newY`, controls stay in RUV-III's input), the integration input (both matrices, with RUV applied and k of 0), the integration export file, the `tmm` and `ruviii` stage matrices (so the comparison grid has one feature set). The RUVs outcome `ruv_controls_removed` decides, so a 0.9.1 product (no outcome) is read as before. Test: test-kit312-trx-controls-removed.R, by value, on the KIT-040 edge corpus (with the run's manifest note).
- I-02: no code change for the dead end (owner: KIT-312 lands together with KIT-315, which opens the lipid/metab panel, VAL-561). The refusal hint now reads "or choose the supplied controls approach for RUV".
- I-03: `collectWorkflowOmicsNormSession` writes `ruv_control_list` (only when there is one) and `loadWorkflowOmicsDaSession` puts it back on the bus (`restoreWorkflowOmicsControlList`). Transcriptomics has no session file in the application, so nothing is saved there: a decision may be needed (the filtered states keep the list in their args).
- I-04: ticket 3.7 as written: at the declared lipid/metab RUV step a listed identifier that the ITSD normalisation removed (`args$ITSDNormalization$itsd_features_per_assay` with `removed_itsd`) is reported as removed as internal standard (a classed message, `ruv_control_list_removed_as_itsd` in the product, a panel line) and is not counted as unmatched; the help text says so. T9 in test-kit312-audit-repairs.R.
- I-05: one base-file branch (staging plus only the changed and new test files); I-06: T6 and T6b in test-kit129-run-path.R (T6b emulated, see predictions); I-07: the harness tests run as a script in the same request; I-08: NEWS and help texts corrected (still drafts for the owner); I-09: R CMD check in the request on the final head; I-10 corrected in predictions.md; I-13: probe/site-results-47306268254.tsv (counts only).
- I-11: the departing tests of 47301450631 for the VAL-410 re-record (bookkeeping digests only: provenance, record, files, value, norm_state, workflow; the states and products are the same): test-prot-norm-core.R (379 to 387 failures): "KIT-111 W1 (a): the DIA normalisation and correlation clicks...", "KIT-111 W1 (a): the DIA_LIMPA pass-through, correlation and RUV covariates...", "KIT-111 W2 (W1 (b)): the DIA normalisation and correlation clicks through the worker...", "KIT-111 W2 (W1 (b)): the DIA_LIMPA correlation and RUV covariates through the worker...", "KIT-111 W2 (R7): a managed publication that fails is completed by the repeated click..."; test-workflow-saved-da.R (196 to 198): "KIT-112 W1 (a): the DIA_LIMPA DA click (dpcDE, no base fit) in process gives the recorded values". Cause: the one added record row (the replay marker), ticket section 7.
- I-12 left to the coordinator (ledger rows). I-14 noted: the trx declaration fixtures fail the corpus manifest digest on the runner on base and head; this request sets MULTISCHOLAR_TRX_MANIFEST_NOTE=1 so those files are not masked.

## Re-send after run 47355699879 (VAL-54 1 of 3)
Run 47355699879 (k312-repair-1, 829fc15e5): clean for the qc-modules, supplied-controls, gui-control-list, correction-pass and kit129-run-path files (fixed; kit129 747/0/0), trx-ruv-designs and dia-limpa-ruv-rules (count-changed only), R CMD check (same six findings) and the msrval script (exit 0). The gui-entry lipid, metab and trx files and omics-binding-steps are message-changed, identical to 47301450631: predicted drift (the control-list label digest and the one added replay-marker row), accepted until VAL-410. Test-mechanics defects, no result: T5 trx (NA ids in the fixture's list) and T9 (F172's standards are matched through the annotation column, so ITSD removed none; the panel assertion matched the approach text). Re-sent with test-only changes (see predictions.md, k312-repair-2).
Noted for the auditor: `trxCanonicalControlIds` (R/func_trx_ruv.R:227) keeps NA while `qcProtectedFeatures` (R/func_general_ruv_factor_count.R:772) drops it, so a list containing NA would be refused spuriously by the consistency rule. Not fixed.

Re-send 47363969402 (k312-repair-2, 90661b84 against kit-312-basefile3): clean. test-kit312-trx-controls-removed.R 5/0/2 on base to 31/0/0 on head (fixed; the T5 trx claims now have a result: the controls are in no reader after the RUVs step, and the kept count is carried); test-kit312-audit-repairs.R 2/4/5 to 26/0/0 (fixed; T9 lipid and metab, the panel line, I-03). Spend of the whole KIT-312 record: see spend.tsv.

## Known limitation A-01 (audit addendum; engineering row; not a landing blocker)
`trxCanonicalControlIds` (R/func_trx_ruv.R:227) keeps NA and empty ids, while `qcProtectedFeatures` (R/func_general_ruv_factor_count.R:772-777) drops them, so `assertRuvProtectedListMatches` (:756-766) refuses a RUV list that contains NA or "" even when the filters ran with the same list, and names the wrong cause. Not reachable from the application or a replay (the design-tab parser ignores empty lines and cannot produce NA; the bus list feeds the filters and RUV alike; recorded lists come from that parser). A script caller could hit it; the effect is a refusal, never a wrong result. The later fix the auditor named: compare after dropping NA and "" on both sides, inside `assertRuvProtectedListMatches` only, which leaves `ruv_control_list_sha256` and the identities unchanged.
## NEWS draft (I-08 residual)
Corrected: DIA with limpa also has its results change (the Changes sentence names it), and the kept-count sentence says it does not hold for DIA with limpa.
## T6b, transcriptomics (audit I-06 minimum)
Added to test-kit129-run-path.R (the classic T6b's helpers are file-local), run as k312-t6b-trx-1; see runs.tsv.

Run 47369622601 (k312-t6b-trx-1, d8815bd72 against kit-312-basefile4): clean. test-kit129-run-path.R base 569/0/16 to head 769/0/0 (fixed); the transcriptomics T6b (earlier rule, marker row removed, with and without a list) passes on both sides. T6b stays an emulation (classic proteomics and transcriptomics), not a record produced on base by the runner: a recorded ticket deviation.
