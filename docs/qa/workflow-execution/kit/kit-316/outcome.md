# KIT-316 outcome (in progress: engineering part verified on its base; origin/v0.9-staging with KIT-312 + KIT-315 and b51b7ba1 (KIT-313) merged; D6 built; origin/kit-314 d2978e775 merged ahead of its landing for the engineering passes; T12 and the batch options' diagnostics built, their run in `runs.tsv`; the harness items and the validation stages open)

Branch `kit-316` on 91d97960 (KIT-314 Part A head), with origin/v0.9-staging 53ab6227 (KIT-312 + KIT-315) merged at 41fe8400. Ticket r1.2, sha256 `7a2372f7...dc02`.

## Parked, and why (coordinator, 2026-12-04: nothing is merged into kit-316 until it lands on v0.9-staging)

| Item | Waits for | Reason |
|---|---|---|
| D6 (the estimated factors) | released: KIT-313 landed (b51b7ba1); built, see "D6, after KIT-313 landed" below | it calls `ruvFactorDesignCorrelation` and `ruvDesignCorrelationReference` |
| T12 (shipped gates in all four omics) | built on origin/kit-314's pushed head (VAL-628 item (d)); see "The batch options' diagnostics" below | its second half reads the batch options; the section is on for all four omics since the merge of staging |
| D1's cost clause and D7 for `batch_in_model` and `groups_all_features_batch` | built on origin/kit-314's pushed head (VAL-628 item (d)); see "The batch options' diagnostics" below | the options do not exist yet |
| Simulator lifecycle and pilot, `predictions.md` section 5, arms 61 to 65 | KIT-314 Part C (cells and seed table) and KIT-313's run copies | ticket 5.1: the predictions are frozen only after both tables are committed; no request before the freeze |
| Public lifecycle and public stage | the coordinator's ledger row extending VAL-557 | ticket 5.1 |
| P-R13 outcome | the public stage (IonStar) | OQ-11 is closed by ledger row VAL-563 (owner, 2026-12-04): "supported on this set" only if all three contrasts lead both by the count and by the share above an overlap of 5 among features with a missing value; "consistent with, not separated from the amount of missing values" if they lead by the count only; "not shown" otherwise. The rule is the one ticket 5.6 already tabulates, so no code or prediction changes; the ticket file (hash-pinned) is not edited, its "pending owner" on that row is read as closed. No outcome exists until the public stage is run |

Released by the merge of origin/v0.9-staging and written (section "After the merge of origin/v0.9-staging"): the lipid/metab half of T9 and the T9 fixture "a control list held pre-selects `supplied_controls`".

## Engineering decisions (recorded here; the coordinator's to confirm)

1. **Automatic deadline inside the compute.** The registry's `worker_deadline` belongs to an operation name and has a floor of 60 s, and the in-process route has no worker deadline. The 300 s limit of the automatic shuffle request is therefore enforced inside `computeRuvDiagnostics` (`ruvDiagWithDeadline`; option `MultiScholaR.ruv_diagnostics_deadline`), the same on both routes; a request by the analyst runs without it under the policy deadline.
2. **Seed constant of this ticket**: `RUV_DIAGNOSTICS_LABEL_SEED` = 20261205 (rule L case iv; the split of the controls in D8).
3. **Rule L, case (iv)**: the observed arrangement is counted with the 999 drawn ones (1,000 values), as it is among the enumerated ones in case (iii).
4. **Rule L, the distinct number** is the labelled number divided by the number of renamings that exchange labels with equal counts in every stratum (exact; 3 against 3 gives 10, 4 against 4 gives 35, 6 against 6 gives 462, the S8 layout 225).
5. **D2's set level and the features it is drawn on.** Ticket 3.7 prices the set level as refits of the features measured in every sample. The share of features above their own 95 % point is therefore recorded twice: over every feature that can be read (`share_above`, the number of the draft sentence) and over the features measured in every sample (`share_above_complete`), and the rearranged-label level belongs to the second. See open question 1.
6. **`estimateRuvFactorCount`** gains `additional_term` only; the removed model is built by the new helper `ruvFactorCountModel` (the same expression as before when the argument is NULL). `removed` reads "groups and the additional term" when the argument is given. No new field is returned.
7. **Diagnostic scale for lipidomics and metabolomics** repeats the panel's log2 rule (`omicsLog2SampleColumns`) on a matrix; scale ids `log2_median`, `raw_log2_median`, `tmm_log_cpm`, version "1".
8. **T6's "exactly one arrangement is strictly above the level"** is asserted on rule L itself with a continuous statistic (35 distinct values); D5's own statistic is a share of a few controls and has ties, so for D5 the test asserts the level against the 34th of the 35 hand-computed shares.

9. **D7, "can no longer be compared".** Counted from an own check per pattern of measured samples (the comparison's weights against the row space of the model on those samples), because limma keeps the comparison when a factor is aliased with it on a feature's samples. A feature is "tested" for a pair in a fit when the pair can be estimated on its samples and a residual degree of freedom is left; `lost` counts the features tested without the terms and not with them, whichever of the two reasons applies.
10. **D7, terms that add nothing.** Columns of the terms that add no rank to the groups on all samples are left out before the fits (one indicator of a batch; a term equal to the groups gives the status `terms_add_nothing`).
11. **D7's overlap reference** is drawn here (`ruvDiagOverlapReference`): the same 2,000 draws as KIT-313's reference (seed 20261204, the same RNG kinds, `length(group) * q` standard normal numbers per draw), read as the overlap term per pair, 95th percentile by `quantile(type = 7)`. KIT-313's function returns a correlation, not an overlap, and is not on this base.
12. **D7's fold-change amount** is the constant `RUV_DIAGNOSTICS_FOLD_CHANGE` = 1 (draft; the owner's).
13. **D8, what "from one half" means.** RUV-III reads every feature of the matrix it is given (the directions come from all features, the factors from the controls), so the held-out half is removed from the matrix of the estimate, not only from the control list. The kernel is passed to `ruvDiagD8` as a function of (controls, excluded features), one per route.
14. **D8's statuses**: `no_list`, `no_factor` (k = 0), `outside_validated_size` (`too_few_controls` below 50 controls measured in every sample, `k_above_limit` above 5), `not_computable` (the kernel refused a half).

15. **Product and record section.** `buildRuvDiagnosticsProduct` returns one product per request (stage and part) for every assay; `ruvDiagnosticsRecordSection` turns it into plain lists (data frames as columns, matrices as rows, named vectors as named lists) and leaves the sample-level plot values (D4's scores and labels) and the estimate's shuffle-by-pattern matrix in the product.
16. **After a run** D2 to D5 are computed on the matrix that entered the RUV step as it is (scale name `as_normalised`), so that D3 reads the run's own saved estimate; only the before stage is put on the diagnostic scale.
17. **D7's shuffled-data noise value** is read from the run's saved estimate (`ruvDiagShuffledNoise`), so the cheap request needs no shuffle.
18. **Sentences.** One function, `ruvDiagnosticSentences`; every word from a `diag_` entry of `omicGuiRuvTexts`, every number through `formatRuvDiagnosticNumber`. D4 has no sentence of its own when D3 has no values. D5 names the group in which the controls are lower, so "lower" never changes with the sign.
19. **Plots** are drawn from the saved values alone (`plotRuvDiagnostic`); D7's axis is log2 with the labels in ratio units and the line at 1; D2's chance law is drawn as the count expected per bin.
20. **Section**: one output per assay row (`ruv_diag_assay<n>`), one plot per diagnostic and row (`ruv_diag_<id>_assay<n>`), D4's colour choice `ruv_diag_d4_colour`, the control `ruv_diag_compute`.

21. **One action per route, registered beside the QC figures.** `lipid_ruv_diagnostics`, `metab_ruv_diagnostics` and `trx_ruv_diagnostics` are publications of their bindings with one handler (`computeWorkflowOmicsRuvDiagnosticsAction`); proteomics has `normalization-ruv-diagnostics` (`computeWorkflowDiaRuvDiagnosticsAction`), registered as `normalization-qc-figures` is. Free-form parameters: `stage`, `part`, `requested`, `control_ids`, `offset`, and from the record's replay only `state`, `no_deadline`, `recorded_timeout`. The action commits nothing, saves one value of numbers and returns its reference; a failure is returned as `display$message` (the final PCA's idiom) and logged by the tab, so that the diagnostics never stop a step or leave the managed runner waiting for a retry.
22. **Where the after stage reads from.** The state the RUV step committed is found in the head's history by its step provenance (`<prefix>_ruv`, `trx_ruvs`; `normalization-ruv`; on DIA with limpa `protein_ruv_covariates` only, since the normalisation before it holds no RUV). The matrix that entered RUV: lipid/metab the state before it in the history; transcriptomics the saved TMM log-CPM product of the step; proteomics the product's `normalized` checkpoint; limpa the state `correlation_filtered`. Factors, k, tested values and saved estimate come from the state's `args` and the step's product, as inventory (b) lists. A run without a RUV step (lipid/metab Skip, proteomics skip, a rule that found no factor on proteomics) gives D2 to D5 on the state's own values and no D7 or D8.
23. **Transcriptomics has no legacy status in D7.** Its test puts the factors in the count model under every option, the grid included, so the legacy sentence ("it tests the corrected values") would be false there; D7 is computed with the run's factors. For the owner to confirm with the wording.
24. **D8's kernel per route** is the run's own function on the entered matrix without the held-out rows: `computeOmicsRuvAssayFactors` (lipid/metab), `trxRuvFactors` on the counts of the state before the step (transcriptomics), `computeProtRuvModelFactors` (proteomics), `computeDiaRuvCovariatesByRule` (limpa). A kernel that refuses or errors gives the status `not_computable` with its reason, never a number.
25. **The head field.** An accepted product is kept on the head as `ruv_diagnostics[[stage]][[part]] = list(source, reference)`, the shape of an entry of `exports` (references only; the head holds no values). The record lists an entry only while its state is in the history (`workflowRecordExportIsCurrent`), so a later normalisation or a changed design drops it. The session's saves reach the product through the head's references.
26. **Triggers.** Frame omics: before on entry to the tab, once per head state and only while the history holds no step of a run after the last Reset; after when a run has finished (`normData$ruv_run_finished`, advanced where the run's completion is told); proteomics: from the head's state at each commit while the tab is shown (before while no RUV step has run, after for the RUV step's state, once per state). On every route a restored project first shows what its head holds. Two requests per stage, cheap then shuffle; under a managed session they are queued on the omic's runner, in process they are computed in place. "Compute" sends the shuffle part with `requested`. *Proteomics, since the repair of on-disk audit F-01: on a managed session nothing is computed in the application; while another module's action holds it the requests wait and are made once it is free (section "On-disk audit F-01 and F-03").*
27. **Replay.** After the last analysis, each recorded stage and part is computed again on the state of the recorded name with `no_deadline`; a recorded timeout is passed as `recorded_timeout` and stays a status without computing. The control list is taken from the step of the record that holds it under the section's hash (a RUV step with supplied controls or a protected quality filter); a record whose diagnostics read a list no step holds is replayed without the list, with a warning of class `workflow_replay_ruv_diagnostics_list`. The section also records `state_name`, which the replay needs because a state's entity id is specific to a store.
28. **Record workbook.** A record with the section gains one sheet `ruv_diagnostics` (one row per recorded value); a record without it has no such sheet.
29. **D1 and a design of one group** (coordinator, 2026-12-04, KIT-314 Part A implementation audit IA-07): `omicBatchDeclaration` returns the class `estimable` for one group, where there is no comparison. D1 returns the status `no_group_contrast` without the class and shows no sentence.

## Deviations from the ticket's text (for the coordinator)

1. T9 lists "choose" and "best" among the words no diagnostics text may hold, and the ticket's own head sentence (3.6) holds both. The test covers every `diag_` entry except `diag_head`, which is kept as the ticket gives it.
2. T9 lists "larger", and the ticket's D3 rule sentence reads "every larger pattern was counted". The draft here reads "every pattern before it was counted", so the test stays strict. The owner's to change.
3. D2's share sentence follows open question 1 (the like-for-like pair first, the share over all readable features as a number without a level).
4. D1's cost sentence (the batch in the statistical model) is not written: the options it describes are KIT-314 Part B (parked). D1 shows the table, the comparisons that can be separated and the sentence for those that cannot.
5. Ticket 3.7 places the before stage "after them in `runOmicNormTabEntry`" and the after stage after the RUV step of the managed sequences. Here the frame omics' requests are observers of their own (tab entry; end of a run) and proteomics' follow the head's state, so that the run sequences and their action lists are not edited and a failed diagnostics request cannot stop a run. Under a managed session the after requests therefore start after the run's last action, not directly after its RUV step. Transcriptomics, which has no entry action, gains the before stage on entry.
6. Ticket 3.7 gives the automatic request "its own `worker_deadline` entry (300 s)"; see engineering decision 1 (the limit is inside the compute, the same on both routes).
7. T11's whole-journey replay (a record replayed on a prepared copy by `replayWorkflowAnalysisRecord`) is not in the test file; the test runs `replayWorkflowRuvDiagnostics`, which that function calls once after the last analysis, on the store the record was made on. T13's managed half is a stand-in runner (the same operation and parameters are queued as are computed in process); no worker process is started in the test file.

8. Ticket 6.1 (c) asks for the dependents "base against head" and prices one full pass, run on the merged head before merge. On this base (before the merges of KIT-312, 315, 313 and KIT-314 Parts B and C) the dependents were run as the launching order asked, but adaptively: the head alone (112 files), then the base for the files not `ok` on the head, 5 of them from run 47317595517 (KIT-314 Part A's dependents, whose head is this base) and 23 from one base request. Both sides of all 112 files would have cost about 80 core-h. A file `ok` on the head has no base side. The pass on the merged head is still owed and is a second full pass in the ticket's sense: it goes to the coordinator before it is requested (see the budget below).
9. On this base the existing test files are not edited: the 10 files whose head differs from the base through this ticket (`dependents.tsv`) hold hard-coded lists, counts and digests of what the ticket changes. Two of them are `ok` on the base and fail on the head: `test-prot-norm-worker-figures.R` (3 expectations) and `test-omic-norm-ruv-design.R` (16). **Coordinator, 2026-12-05: these two are made green on the merged head, test-only, as KIT-314 did for its catalogue enumerations, each changed line named in the predictions**: the two request names in three expected action lists, `ruv_diag_assay<n>` in four expected output lists, and the three disclosure assertions scoped to the k rule's own `<details class="ruv-design-k-why">`. Pending the merge of origin/v0.9-staging. The other eight fail on the base already and stay for the VAL-410 re-record.

## Engineering verification on this base (head f8509a3ae; base 91d97960)

| Step | Run | Result |
|---|---|---|
| New files, base + files against head | 47327201505, 47331802962, 47335801483, 47375559193, 47379881001 | base: every value test fails for the stated reason and the T4 guard passes; head: `test-kit316-ruv-diagnostics.R` 33 tests, 346 expectations; `test-kit316-ruv-diagnostics-panel.R` 15 tests, 359 expectations; none failed, none skipped. One correction of a test's own expectation (the after stage's scale name in the transcriptomics test) |
| Dependents | 47339543118 (head, 112 files), 47360996745 and 47317595517 (base) | 84 `ok` on the head; 18 fail with the same failures on the base (not this ticket's); 10 differ through this ticket, every difference of predicted classes 1 to 4 (lists of registered operations and publications; UI digests and registered outputs; request, call and notice lists; counts of store entries). Per file in `dependents.tsv`. No state, table, existing figure, statistic or output hash differs between base and head; the lipidomics and metabolomics UI digests are the base's (the section is not shown for them on this base) |
| R CMD check, base against head | 47339538165 | 0 ERRORs, 3 WARNINGs, 3 NOTEs on both sides; the 6 findings identical; build and install complete on both |

The dependents and the check ran on 75fd4b94. The commits after it change the panel test file and this directory only (`git diff 75fd4b94 HEAD -- R DESCRIPTION NAMESPACE man NEWS.md` is empty), so their evidence is the final head's package code's.

Predictions that missed, stated as they were: E9 placed `test-omic-da-module.R`, `test-omic-summary-module.R`, `test-workflow-trx-declarations.R` and `test-workflow-omics-declarations.R` among the files unchanged against the base; each carries differences of classes 1, 3 or 4. E6 expected further lines in the four `test-gui-entry-*.R` files; their counts and failures are the base's. E10 expected the scale name `tmm_log_cpm` after a transcriptomics run; the product records `as_normalised` on every route.

Seen in the dependents and worth the owner's eye (no string of this ticket): under a managed session the two diagnostics requests after a run show the runner's ordinary notice "Applying transcriptomics step ..." twice more, after "Normalization complete!" (captured in `test-trx-norm-module.R`, `test-omic-da-module.R` and `test-omic-summary-module.R`). The notice is the managed runner's for every queued action.

**The D7 noise term of 1.00 beside D3's 0.65 on the automatic grid's run (coordinator, 2026-12-05): a real property of the legacy grid's factors, not a defect of the diagnostics.** Read from the code and reproduced from the stored synthetic corpus without R (`d7-noise-reproduction.py`, output `d7-noise-reproduction.txt`; it gives the journey's own numbers: 187 genes, pattern shares 34.9, 26.1 and 13.6 %, 0.65 for three patterns, and for the grid's run noise 1.00, overlap 1.04, product 1.03).
- Factor source. The legacy grid's kernel `trxRuvs` runs `RUVSeq::RUVs` on the raw filtered counts (`R/func_trx_ruv.R:150-155`: `newSeqExpressionSet(counts = round(filtered_counts))`, then `RUVs(set, cIdx, k, scIdx)`), with no depth normalisation before it. The declared designs run it on upper-quartile counts (`R/func_trx_ruv.R:372`, `trxRuvFactors`). The corpus's runs differ in depth up to four-fold (`library_factor_range` 0.5 to 2), so on raw counts the largest difference between runs of one group is depth, and the first factor is depth: its correlation with the log library size is 0.98 (0.98 within groups), and 2 % of its within-group variation lies in the four leading patterns of the log-CPM residuals. The second factor lies in those patterns (99 %).
- Scale of the test. D7 fits the saved TMM log-CPM of the state's genes (`R/utils_workflow_trx_declarations.R:1271`, `test_values`), from which depth is already removed, as the count model's offsets remove it in the test itself (`trxDaFormula`, `R/utils_workflow_trx_declarations.R:591-596`: `~ 0 + group + W_1 + W_2` on the state's counts). So one of the two factors explains nothing of a typical gene there and costs one of its 10 residual degrees of freedom; the other removes about a fifth of the residual. The two cancel: 1.00.
- Alignment. Not the cause: the factors carry the runs as row names from `pData` (`R/func_trx_ruv.R:156-157`) and the action reads them by name (`R/utils_workflow_trx_declarations.R:1270`); the reproduction, which aligns by name independently, gives the same three numbers; and for the declared design the route test compares D7 with direct `RUVSeq::RUVs` factors matched by sample name (run 47379881001).
- D3's 0.65 is the same quantity for another set of factors: the three leading patterns of the log-CPM residuals themselves (the corpus's runs are pairs of technical replicates of three samples per group, not declared in that journey, so the residuals of every gene lie mostly in four directions). With the declared design's kernel on the same corpus the reproduction gives 0.84 for two factors, the value of the two leading patterns. D3's sentence already says for transcriptomics that the run estimates its factors on another scale of the counts.
- Consequence outside this ticket (not changed here; for the legacy-pipeline change report): under the automatic grid the first transcriptomics factor can be sequencing depth, which the count model already has as an offset. D7 shows it as a noise number that does not fall.

Budget: the engineering ceiling is 124 core-h (coordinator, 2026-12-05: 79 raised by 45 for the dependents pass on the merged head; the adaptive method is accepted as a recorded deviation). Spent 64.70 core-h in 8 runs (`spend.tsv`), of which the dependents 55.45 (head 43.19, base 12.26). The merged-head pass at this ticket's observed cost is about 43 core-h for the head side, more with a base side for the files that differ.

## After the merge of origin/v0.9-staging (41fe8400: KIT-312 and KIT-315; coordinator, 2026-12-05)

- **Conflict:** `NEWS.md` only (both sides added entries under the unreleased heading; the KIT-316 draft entry is kept first, then staging's KIT-315 and KIT-312 entries as they are). Every other file merged without a conflict.
- **This ticket's R code:** no line changed for the merge. What staging brought and how the diagnostics meet it: the held control list on the bus is what D5 and D8 read before a run (`omicNormRuvInput`); under `supplied_controls` the listed controls are removed at the end of the RUV step (VAL-567), and the after-stage readers already read the matrix that entered the RUV step (controls in it) for D2 to D5 and D8 and the values the test uses (controls out) for D7; `omicGuiRuvDesignEnabled` is TRUE for every omic when the option is unset, so the section and its two requests are now on in lipidomics and metabolomics; the Skip entry, the pre-selection and the run settings are untouched by any diagnostic (T9).
- **Observation, lipidomics and metabolomics:** with ITSD normalisation on, the listed internal standards are removed by that step before RUV (VAL-568), so the number of controls D5 finds can differ between the before stage and the after stage. The sentence prints the count it used at each stage.
- **Tests written on the merged head:** the lipid/metab half of T9 (every `diag_` text is present in each omic's run table and holds no verdict word) and the T9 guard with a held control list (settings identical with the diagnostics absent, present and extreme, for Skip, the declared design, legacy and `supplied_controls` with a list); the two test files made green, test-only, each changed line named in prediction E11.
- **Run 47431910208** (`kit316-h-merged-1`, head adc3d41a against base 063b89a2 = the same tree without this ticket's `R/`, `DESCRIPTION`, `NEWS.md` and docs): as predicted in 10 of 11 files. Statistics file 33 tests, 346 expectations; panel file 15 tests, 453 expectations; `test-prot-norm-worker-figures.R` base 68 passed and 3 failed, head 71 passed; `test-omic-norm-ruv-design.R` base 1,149 passed and 4 failed, head 1,153 passed; the KIT-315 panel file 224 on both sides; `test-kit312-audit-repairs.R` 26, `test-kit312-correction-pass.R` 44, `test-kit294-lipid-metab-ruv-default.R` 66 and `test-kit304-prot-ruv-default.R` 82 on both sides; `test-omic-norm-module.R` 550 passed and 89 failed on both sides, its 9 failing tests differing between the sides only by the `ruv_diag` output ids and the digests that hold them (classes 2 and 3; the file holds frozen lists that KIT-312 and KIT-315 already moved, re-recorded at VAL-410). **Not as predicted:** `test-kit312-trx-controls-removed.R`, 23 passed and 2 failed on both sides: both are the corpus manifest digest of `trxDeclReference`, which differs off the laptop unless the request sets `MULTISCHOLAR_TRX_MANIFEST_NOTE=1`; my request did not. An instrument defect of the request, the same on both sides (VAL-54); the file is re-sent alone with the switch (E11 addendum).

## After the merge of origin/v0.9-staging b51b7ba1 (d69c18d27: KIT-313; coordinator, 2026-12-05; parse check only)

- **Merge.** A normal merge, no rebase. One conflict, `DESCRIPTION`: both sides added a file to Collate after `func_general_ruv_factor_count.R`; both are kept, `func_ruv_first_pass.R` before `func_ruv_diagnostics.R` (the diagnostics file will read the first-pass functions for D6, not the reverse). Nothing in it needed the coordinator's decision. `NEWS.md` and eight R files changed on both sides and merged without conflict (`func_general_ruv_factor_count.R`, `mod_omic_norm_panels.R`, `utils_omic_gui_config.R`, `utils_workflow_analysis_record.R`, `utils_workflow_dia_products.R`, `utils_workflow_omics_declarations.R`, `utils_workflow_operations.R`, `utils_workflow_trx_declarations.R`).
- **Checked by reading:** no top-level name is defined twice in `R/`; every function signature KIT-313 changed only gained arguments with defaults, and no line this ticket added calls one of those functions; the five KIT-313 simulator files at the pin 4c4a3c10 are byte-identical on the merged head.
- **Parse check** (run 47486132147 at 9f4d0101f, as predicted in L1 addendum C): the package installs and loads; the 8 R files of `sim/` parse; the dry runs apply 27, 22, 23 and 18 edits and the patched texts parse.
- **Not verified on this head, and not claimed:** no test file ran. In particular the tests of this ticket and the dependents have not run beside KIT-313's code (its new control rule `first_pass_least_changed`, the first-pass parameters in the requests, its marker rows in the analysis record and its texts in the same list as this ticket's draft strings); the difference classes of the dependents (registered operations and outputs, request and notice lists, counts of publications) will move again. That is the merged-head engineering pass, after KIT-314 lands.
- **How a first-pass run reads in the diagnostics today:** the run inputs class it as neither "all features" nor "supplied" nor legacy, so D7 is computed with its factors and D8 is not; D6 and D7's reading under the first pass are the parked work this merge releases on the KIT-313 side.
- **Still as before this merge:** KIT-314's run copies pinned at 85f528d1 (item 14 below), the lipid/metab run copy, the lifecycle of record.
- **VAL-597 (the legacy transcriptomics grid will estimate on upper-quartile counts, KIT-318) and D7.** D7's computation does not depend on that arm: it reads whatever factors the run put in the model. No mark of section 5 and no unit of the public stage depends on it either (arms 62 to 65 follow the script's arms 7, 8, 31, 51 and 52, which already estimate on upper-quartile counts; 6.3 runs the after diagnostics for `groups_all_features` and `supplied_controls` only). What does depend on it is description: (1) the explanation recorded above, "the D7 noise term of 1.00 beside D3's 0.65 on the automatic grid's run", rests on the grid running `RUVSeq::RUVs` on raw counts so that its first factor is sequencing depth; after KIT-318 that cause is gone, the noise term of the grid's run should fall towards D3's number, and the reproduction (`d7-noise-reproduction.py`: 1.00, 1.04, 1.03) describes the 0.9.1 kernel only; (2) the D3 and D7 sentences of the grid's run in the captured outputs of the module journeys will change (predicted drift, for the VAL-410 re-record; no test of this ticket compares those numbers); (3) the note for the legacy-pipeline change report ("under the automatic grid the first transcriptomics factor can be sequencing depth") becomes the before-state of that change. Nothing is edited now; the paragraph above is to be marked "as of 0.9.1's kernel" when KIT-318 is merged here.
- **VAL-595 suspended (VAL-598): the lipid/metab pre-selection stays Skip.** No text, test or diagnostic of this ticket mentions or reads the pre-selection (searched: the two diagnostics files, the `diag_` strings, this file and `predictions.md`), so nothing changes here.

## D6, after KIT-313 landed (coordinator, 2026-12-05: implementation and unit tests only; no simulator or counted send, no section-5 freeze, until KIT-314 lands and the run copies are re-pinned)

**Bounded item.** D6 in the package with its unit tests (ticket 3.3, 3.5, 3.6, T7); arm 64 and its reference arm 31 in the run copies, in code only; D7's reading under the first pass is the simulator's mark on H65 (5.4 A2) and stays unsent. Exit: the fail-first pair of prediction E12 as predicted, and a parse check of the run copies.

**What was built.**
- `ruvDiagD6` (`R/func_ruv_diagnostics.R`): per factor the multiple correlation with the groups and, with a declared batch, with the batch; all factors jointly with the groups by `ruvFactorDesignCorrelation`; references by `ruvDesignCorrelationReference` with k = 1 beside each factor, the run's k beside the joint value, and k = 1 on the batch column beside the batch values (K-13). Neither KIT-313 function, nor `ruvDesignSeInflation`, is edited. Statuses: `ok`, `legacy_option`, `no_terms` (the run estimated no factor), `not_computable` (one group). It is returned with D7 by the cheap part of the after stage, and is computed under declared technical replicates as without them (ticket 3.5).
- The run inputs of the three routes carry two more fields: the per-factor values the step saved for UVR-070, and whether the step ran KIT-313's check. No RUV record field, product field or warning class is added (T10).
- Panel: one sentence per factor, one per factor for the batch when declared, one for the joint value; the plot (each factor's sample values by group, one panel per factor, colour by the batch when declared) with its sentences as alternative text; heading "The estimated factors". The record section keeps every number and drops the sample values, as for D4.
- Run copies (code only): D6 is in the after-stage product of arms 62, 63 and 64, so its leaves are in their rows; the direct-call comparison of arm 62 now covers D6 and D7; the lifecycle's complete set gains H65 with arms 31 and 64 and expects a D6 status; `k316Arms` runs the reference arm 31 on H65 only (the base scripts offer it on every cell, and one arm list serves a whole request).

**Engineering choices and readings (mine; for the coordinator and the auditor).**
1. *"The recorded UVR-070 value, not recomputed."* The steps of classic proteomics, DIA with limpa, lipidomics and metabolomics save the check with one value per factor in their product; D6 shows those (`association_source = "recorded"`). The transcriptomics step keeps the record fields only, which hold the largest value and not one per factor (`ruvGroupAssociationRecordFields`). Adding the per-factor values there would add a field to the RUV step's outcomes, which T10 forbids. So for transcriptomics, and for the run copies (which have no step record), D6 calls UVR-070's own function on the same factors (`association_source = "computed"`); the route test asserts that its largest value is the recorded one.
2. *Under `first_pass_nulls`* (ticket section 9): the product holds the joint value and its reference for every new design; the sentence leaves the joint clause out whenever the step ran KIT-313's check, whose own text reads that value. The flag is "the step saved KIT-313's check", not the design's name, so a replay of a record made under the earlier rule (no check, no KIT-313 text) shows the joint clause.
3. *One factor.* With k = 1 the joint value is the factor's own value with the same reference; the joint sentence is shown only for two or more factors.
4. *"D6 adds only numbers they do not show" (3.6).* UVR-070's text shows the largest per-factor value for every new design, and the ticket's own draft of D6 prints each factor's value. I read the rule as: no second verdict and no second reading of the joint value. D6's per-factor sentence therefore repeats, for the factor with the largest value, the number UVR-070's text shows, beside a different reference (a random factor, where UVR-070 gives its detection limit). With one factor under the first pass the same number also stands in KIT-313's text. For the owner's wording pass.
5. *A legacy option: one sentence.* The ticket replaces D6, D7 and D8 by one sentence. Before this commit D7 and D8 each showed it; now the product holds the status for all three and the sentence is shown once, under D7's heading. One existing expectation of T14 changed with it (D8's legacy status now gives no sentence).
6. *Technical replicates.* D6 is shown as the ticket says. Its reference treats the injections as exchangeable samples, like KIT-313's check does; the ticket's rule K-11 withholds the other chance levels under technical replicates but names D6 as shown. Not changed; stated for the owner.
7. *Samples.* The recorded per-factor values are the step's, on all its samples; the joint value and the plot use the samples that have a group, as every other diagnostic.

**Not done here, and why.**
- The three medians per reference arm (ticket 5.1: unmoderated and moderated standard-error ratios and the half-width ratio against arm 1) are not built, for arm 31 or any other. They hook into each script's test function, and KIT-314's landed copies change those (arm 7 under VAL-590, the package route in lipid/metab). Built once, on the re-pinned copies, at the merged-head step.
- Arm 65, reference arms 51, 52 and 17, the batch options' D6 (under `groups_all_features_batch` D6 must read the factors alone, not the batch columns of the model) and T12: KIT-314.
- No lifecycle ran with D6, arm 64 or arm 31: the lifecycle of record is the merged head's.

**Verification.** Prediction E12; runs in `runs.tsv`.

## origin/kit-314 merged ahead of its landing, the run copies re-pinned (coordinator, 2026-12-05: "go wide"; predictions L2 and E13)

**Bounded item.** Merge origin/kit-314's pushed head; re-pin KIT-314's run copies; run the lifecycles and the unit-test pass on that head, as engineering. Held as before: counted simulator requests, the section-5 freeze, the public stage. Exit: the results read against L2 and E13 and recorded.

- **Merge** 9706ff732: origin/kit-314 001e3a5e (KIT-314 Part B and C on staging b51b7ba1), a normal merge, no conflict. By reading: no top-level name is defined twice in `R/`; the Collate order holds. KIT-314 has not landed: if it changes, it is merged again and only what the change touches is repeated, each repeat recorded as one. origin/v0.9-staging is ahead by ledger rows only and is not merged.
- **Pins** (item 14 below, done for this head; done again when KIT-314 lands): all five KIT-314 run copies at 001e3a5e, `k314_s4.R` among them; sha256 in `sim/k316_common.R` and in L2. Every anchor of the four run copies is found exactly once and the patched texts balance (local emulation; the runner's parse check is the first script of each lifecycle request).
- **Run copies** changed as L2 lists: arm 62 without the extended limit's guard (it follows arm 7); `K124_FIRST_RUN` from argument 6; the lipid/metab copy rebuilt on `k314_s4.R`, its arm 62 on the package's factors.
- **Engineering choice (mine): arm 62 in lipid/metab follows the package's arm 7.** KIT-314 made arm 7 of that script a package-route arm on every cell. Arm 62 is "the diagnostics of arm 7's factors", so it now takes those factors and not the harness's `ruvW`. The two are meant to be the same on complete data; no check of that is added.
- **Facts for the section-5 freeze** that KIT-314's copies changed: L2 lists five (lipid/metab now has KIT-314's cells; S8 has no arm 63 in any script; arm 31's first pass in lipid/metab reads the package's table; the pilot's lipid/metab seconds are out of date). Decision 10's third fact ("lipid/metab defines no BP25, BP50, BU, BC or BM") no longer describes the scripts.
- **Not built yet at that point** (D1's cost clause, D7 and D6 for the batch designs and T12 are built since: the section "The batch options' diagnostics" below; the harness items are still open): arm 65 and the reference arms 51, 52 and 17 in this ticket's arm lists; the three medians per reference arm; D1's cost clause; D7 and D6 for `batch_in_model` and `groups_all_features_batch`; T12. The pass of E13 therefore does not cover them, and what they change is run again when they are built.
- **Shards.** The coordinator asked for the widest sharding the runners accept. The unit-test pass uses 8 shards and one single-file request, not 20: one file takes about 70 minutes alone, so more jobs end no sooner and each costs 0.7 core-h of set-up; the engineering line has about 52 core-h left and the pass needs about 46.
- **Lifecycles (runs 47492541977, 47492544266, 47492546623, 47492548708; head 11d432439; as L2 predicted).** In each of the four scripts the parse check passes (dry runs 27, 22, 23 and 35 edits) and all 85 lifecycle checks pass: no row crashed, none was refused; arm 61 and arm 62 equal the direct calls (largest difference 0); arm 64 and the reference arm 31 run on H65 alone; BN and BA are `aliased`; the seeds follow the rule; C0's and S8's data fingerprints equal the unpatched KIT-313 script's; the forced, timeout and unknown-cell parts behave as designed. What had not run before did run: D6 in a run copy, arm 64, arm 31 through this ticket's arm list, H65, and the lipid/metab copy on `k314_s4.R` with arm 62 on the package's factors. 5.83 core-h, on the simulator line. Not the lifecycle of record: that is the landed head's.
- **Seconds seen** (per run, the lifecycle's small set; for the projection that is redone before any counted request, not a result): transcriptomics' arm 61 is the slow one (the shuffle part 39 s on average, at most 68 s); lipid/metab's package-route arms 1 and 7 take 0.1 and 0.3 s.
- **KIT-314 moved again (merge 79a153368, origin/kit-314 d2978e775).** Its audit repairs N-10 to N-13: two record lists name the batch only where one is declared (`computeProtRuvModelFactors`, `trxChooseRuvDesign`), three test files, NEWS. No run copy changed (the five pinned files are byte-identical at d2978e775, so the pins stand) and neither function nor field is read by this ticket's code, tests or run copies. NEWS conflicted in the unreleased list; both draft entries are kept. The lifecycles are not repeated for it; the unit-test repeat is in `runs.tsv` when it is in.
- **Unit-test pass (runs 47492537778 and 47492539943; head 11d432439, before the F-01 repair; as E13 predicted but for one file).** 126 files: 103 `ok`, 23 `failed`, no time-out, no crash. Both KIT-316 files `ok` (393 and 538 expectations). R CMD check: 0 errors, 3 warnings, 3 notes, the counts of KIT-314's check at 001e3a5e.
  - Files that KIT-314's own pass at 001e3a5e holds: the same status and counts on this head, except `test-omic-da-module.R` (187 failed against 181) and `test-omic-summary-module.R` (39 against 31). The 6 and 8 further expectations are the stored files, notices, operations and calls of the transcriptomics journey's normalisation steps, which gain the diagnostics' requests and publications (classes 3 and 4; the same tests the earlier base comparison named). They stay for the VAL-410 re-record.
  - Files outside KIT-314's list that fail: 10 have exactly the counts of this ticket's earlier pass (run 47339543118, whose base side was read then); 4 fail in fewer expectations with the transcriptomics switch set; 6 that failed then are `ok` now. **No base request at 001e3a5e was sent for these 14** (E13 said one would be; the engineering line does not hold it), so for them "as at the base" rests on the earlier comparison at 91d97960, not on a run at 001e3a5e.
  - **Not predicted: `test-kit261-norm-run-button.R` fails in 2 expectations** (lipidomics and metabolomics, "G2, G3"; `ok` in the earlier pass). The test holds the tab's entry figures, presses "Run" after them and expects the press's first operation to be the run's figures. On this head the tab entry's two diagnostics requests, queued behind the held figures, run first. This ticket's (class 3), visible since KIT-315's panel put the section on these two omics. **Corrected test-only**, by the coordinator's rule for the two files of item 9 above (a file that is `ok` on the base and fails on the head through a hard-coded list or count): one line added that leaves the diagnostics' operations out of the list before the first is read (`test-kit261-norm-run-button.R`, the "G2, G3" test). One correction pass; re-run in E15.
  - **For the coordinator's eye, no change made:** what that test shows is the order on the worker routes: the tab entry's diagnostics requests occupy the worker ahead of a "Run" pressed right after the tab is opened (the shuffle part stops by itself after 300 s at most, ticket 3.7). Whether the button is refused or the run waits during that time is not what this test reads. With the F-01 repair the proteomics requests are the worker's in every case as well.
  - 43.86 core-h; the engineering line stands at 117.88 of 124.
- **Repeats after the F-01 repair and KIT-314's N-10 change (run 47500766157, head 5b3b44a59; as E15 predicted).** The ten test files that drive the proteomics normalisation server have the status and counts of the pass above (`test-omic-norm-module.R` fails in the same 89 expectations with the same messages). `test-kit261-norm-run-button.R` is `ok` (105). The five KIT-314 and KIT-313 files are `ok`; the two KIT-314 changed hold its new N-10 guards (55 and 41 expectations). 5.80 core-h (the job ran 86 minutes where 77 were estimated).
- **Not repeated, for the budget:** for F-01, `test-prot-norm-core.R` and `test-gui-entry-proteomics.R` (both fail on the base already, in 387 and 116 expectations; 54 minutes of tests); for N-10, `test-kit129-run-path.R` (it holds KIT-314's new N-12 test), `test-kit200-prot-da-no-value-proteins.R`, `test-trx-ruv-designs.R`, `test-prot-ruv-factors-in-model.R`, `test-workflow-analysis-record.R`. Nothing has run on the head since the merge of staging 3c77d97e9 and the `control_ids` change (E16).
- **Spend at this point: engineering 123.68 of 124 core-h; simulators 54.27 of 405; public 0 of 61; ticket 177.95 of 580.** Nothing further can be sent on the engineering line. What still needs it: the pair of E16, the files not repeated above, and every unit-test run of the items not built yet. The coordinator's to decide.
- **Decided by the coordinator (2026-12-05, ledger VAL-628).** The engineering ceiling is 170 core-h; each send is projected first and none crosses it. F-03 is not closed on run 47493307915 alone: one more memory run on the simulator line with the same script, extended (R's used memory at each reset; a fresh shuffle inside the action with no saved estimate); no code change for it; the implementation audit judges it. The one-line edit of `test-kit261-norm-run-button.R` is accepted. The run order (the tab entry's diagnostics ahead of a "Run" pressed right after) is a known limit of 0.9.2, for the change report. The strings stay in the owner's wording batch. The staging merge was allowed. Order of work: the `control_ids` pair (E16), the files not repeated (E17), the memory run (M2), then the items not built.

## The batch options' diagnostics: D1's cost clause, D7 and D6 after a batch design, T12 (coordinator, 2026-12-05, VAL-628 item (d); prediction E18)

**Bounded item.** Ticket 3.3 (D1, D6, D7), 3.5 (the row of `batch_in_model` and `groups_all_features_batch`), 3.6 (D1's first sentence), section 9's caption, T7 and T12. Files: `R/func_ruv_diagnostics.R` (`computeRuvDiagnosticsOfRun` only), the three run-input builders, `R/mod_omic_norm_ruv_diagnostics.R`, `R/utils_omic_gui_config.R`, the two KIT-316 test files. Exit: the fail-first pair read against E18. No RUV or DA function, and none of `ruvDiagD1`, `ruvDiagD6`, `ruvDiagD7`, is edited: each already took what is needed (D1 held the layout's overlap and both residual degrees of freedom; D7 took any model columns; T7's "batch terms equal D1" already held at function level).

**What is built.**
- **After a run of a batch design** (`run$batch_in_model`, set by each route's builder when the state's declaration names `ruv_batch_column`): D7's terms are the run's factors, where the design estimated any, with the indicator columns of the declared batch; the two fits, the counts and the medians are D7's own, unchanged. D6 reads the estimated factors alone, so `batch_in_model` has no D6 and `groups_all_features_batch` has D6 of its factors (with the batch sentence, as for any design with a declared batch).
- **D7's value after such a run** names what it describes (`batch_in_model`, and `k`, the number of factors among the terms) and holds per comparison the batch's overlap on all samples (`layout`: D1's number). A run of any other design returns exactly the value it returned before: no field is added, so no stored reference of another design moves.
- **D1's cost of the batch in the model**, one sentence per comparison that can be separated, shown only while the batch options are offered (`omicGuiRuvBatchOptionsEnabled()`, test features on). D1's other sentences are shown as before, always.
- **The caption** after a run of a batch design: "After your normalisation, before the batch is removed for plots." (draft).
- **T12**: the section in all four omics with the option unset, one row per assay slot; lipidomics and metabolomics with Skip pre-selected and D1 to D5 per assay before any run; no batch option offered in any of the five option tables with a declared, estimable batch (so no run of one, and no D7 of one, can arise there); no batch clause in D1.

**Engineering choices (mine; the first two for the coordinator's eye).**
1. *No random-factor reference and no shuffled-data noise value when the batch is among the terms.* The ticket gives both for factors ("95th percentile for 2,000 random factor sets of the same size"; "the shuffled-data value of D3" for factors that are the leading patterns of all features) and says of batch terms "exact from the layout". After `batch_in_model` the layout's number is the whole reference. After `groups_all_features_batch` the terms are the factors and the batch together: a random-factor level for the factors alone, or D3's shuffled value for k factors alone, would stand beside a number that also holds the batch, so neither is shown; the layout's number is shown as the batch's part. If the owner wants a reference for the factors beside the batch, it is a defined addition (random factor sets of size k added to the groups and the batch), not built.
2. *The layout's number is shown under D7 as one more sentence* ("From the layout alone, with every sample measured, the batch gives an overlap of {1.06}."). It is D1's number, computed by D1's function on the samples that have a group.
3. *The flag travels on D7's value whatever its status* (also "not available yet with technical replicates"), so that the caption can tell a batch run where D7 has no number.
4. *"{1} fewer degrees of freedom"* is one template, as the ticket's draft has it; no singular form is added (owner's wording).
5. *The cost sentence is per separable comparison.* A comparison in `inestimable_pairs` keeps its own sentence and gets no cost.

**A defect of this ticket's earlier code, repaired here (classic proteomics, a new design without factors).** The builder of the proteomics routes read the tested matrix from `args$ruv_uncorrected_quant`. A new design without factors (`none`, a rule that found no factor, `batch_in_model`) stores none: its test reads the state's own table. By reading, the after stage failed there with a message in place of D2 to D5. The builder now reads the state's own table for such a state. The new proteomics test runs `none` first; the base side of the pair shows the message, or shows that the reading was wrong (E18).

**Not covered by a route-level test: DIA with limpa.** No test of this ticket runs the limpa route through a store. The limpa state's flag is the same line as the classic one (`args$ruvCovariates$ruv_batch_column`), which the proteomics test covers; the limpa tested matrix (the EList's values) is unchanged.

**Verification.** Prediction E18; the run in `runs.tsv` when it is in.

**Result (run 47511551001, head 56fc72c38 against base + file 31b32b773; as E18 predicted except one test's mechanics).**
- Head: the unit file `ok`, 416 expectations. The panel file: 655 passed and 1 error, in T12 alone: the test stood above the helpers it calls and stopped with `could not find function "kit316RouteObject"`. The sentence test and the three route tests (lipidomics, proteomics `none` and the batch alone, transcriptomics) pass. `test-kit261-norm-run-button.R` `ok` 105, `test-prot-norm-worker-figures.R` `ok` 71.
- Base + file: the unit file fails in the new T7 test alone (7 failures, then an error). The panel file: the sentence test errors at `diag_d1_cost`; the lipidomics test fails in 7 expectations and the transcriptomics test in 5, without error; **the proteomics test errors in its `none` half with the action's own message (`'data' must be of a vector type, was 'NULL'`): the defect found by reading was real** and is repaired on the head; T12 errors as on the head. Dependents `ok`.
- T12 is moved, unchanged, below its helpers and the panel file re-sent on the head alone (E18 addendum; VAL-537 re-send 1 of at most 3). T12's base side stays unobserved.
- 4.98 core-h; engineering 139.14 of 170.
- **The re-send (run 47515210119, head 31d799fb0, the panel file alone; as the E18 addendum predicted).** `ok`, 666 expectations, none failed: T12 passes with its 34. 1.04 core-h; engineering 140.18 of 170.

## KIT-314 landed: origin/v0.9-staging 61a21c02 merged, the run copies re-pinned (coordinator, 2026-12-05)

- **Merge** 25635cef7: origin/v0.9-staging 61a21c028 (KIT-314 landed there with merge 9c44a281; KIT-319 and ledger rows beside it), a normal merge, no conflict; NEWS keeps every draft entry (KIT-316, KIT-314, KIT-319, KIT-315, KIT-312).
- **What it brings beyond the heads already merged here** (origin/kit-314 d2978e775, staging 3c77d97e9): package code in one file, `R/mod_omic_qc_tabs.R` (KIT-319's note in the intensity-filter tab of lipidomics and metabolomics), its test file, two other test files of the QC tab, records and ledger rows. No function this ticket's code, tests or run copies read is changed.
- **Pins.** The five KIT-314 run copies and the five KIT-313 ones are byte-identical at the landed head (sha256 as pinned); the pin's commit now names the landed merge 9c44a2811 in place of 001e3a5ec. Nothing else in the run copies changes for the landing.
- **What is repeated for it:** nothing by itself. The lifecycle of record and the unit-test pass of record run on the head that also holds the harness items below (arm 65, the reference arms, the three medians), once.


## The harness items after KIT-314 landed: arm 65, the reference arms, their medians (prediction L3)

**Bounded item.** Ticket 5.1 and 5.2, in `sim/` only: arm 65 in the four run copies; the reference arms 51, 52 and 17 in this ticket's arm lists; the three medians per reference-arm row, with what A3 needs for D1; the lifecycle's checks for them. Files: `k316_common.R`, `k316_s1.R` to `k316_s4.R`, `k316_lifecycle.R`. Checks: the splice emulation and bracket balance locally; the parse check and the four lifecycles on runners (L3). Exit: L3 as predicted; that run is then the lifecycle of record.

**What is built.** As L3 lists it. One helper per concern in `k316_common.R`: `k316BatchRunOf` and `k316BatchPieces` (arm 65), `k316FitSe`, `k316WithSe`, `k316SeRatios` (the column `se`). Each test's table carries its fit's standard errors as an attribute to the script's row loop; no test is run twice and no estimate is added.

**Departures and choices (reported).**
- Transcriptomics has no `se` column value: the test has no standard error of the form 5.1 names. No substitute was invented.
- In limpa the unscaled standard-error ratio is not a layout-only number (weights): A3 for D1 cannot be read there as written. Raised for the freeze.
- An arm 65 whose declaration or whose arm 52 is refused keeps an `ok` row with a status key; a refused reference arm (scored as arm 1 by the scripts) has no `se`.

**Result (L3; head 2e17ab57e; blind, not counted evidence).**

| Script | Run | Parse (edits) | Lifecycle checks | Rows | Against L3 |
|---|---|---|---|---|---|
| classic | 47513663931 | ok (30) | 89 of 89 | 395, all `ok` | as predicted |
| limpa | 47513666710 | ok (25) | 89 of 89 | 250, all `ok` | as predicted |
| transcriptomics | 47513668986 | ok (23) | 88 of 88 | 250, all `ok` | as predicted |
| lipid/metab | 47513671634 | ok (41) | no result | none | instrument defect, corrected once, re-sent |
| lipid/metab, re-send 1 of 3 | 47517420508 (head 213baafb1) | ok (42) | 89 of 89 | 395, all `ok` | as the L3 addendum predicted |

- **Lipid/metab gave no result.** Every start of the run copy stopped before its first run at the script's own start-up check ("lipid/metab sharing check failed: kernel_lipid_equals_metab"): that check compares the lipid kernel's table with the metabolomics kernel's by `identical`, and the attribute this copy adds to the lipid kernel's table (the fit's standard errors) made the objects differ. No value of a test changed. One anchored edit more in `k316_s4.R` (the comparison reads the table without the attribute); re-sent alone as `kit316-s-lc-s4-5` (L3 addendum; VAL-537, re-send 1 of at most 3).
- **Seconds per run on S8, the arms first run here** (the lifecycle's five runs; for the projection, not a result): classic arm 17 0.07, arm 51 0.09, arm 52 0.87, arm 65 1.84; limpa 0.14, 1.38, 8.66, 8.82; transcriptomics 1.93, 1.55, 1.71, 3.32. On H65: arm 31 1.09, 0.50 and 2.01; arm 64 1.85, 2.72 and 3.71.
- **The lifecycles of record are 47513663931, 47513666710, 47513668986 and 47517420508.** The three that passed were not repeated: the correction changes `k316_s4.R` alone.
- Lipid/metab on S8: arm 17 0.22, arm 51 0.24, arm 52 0.46, arm 65 3.75 seconds per run; on H65 arm 31 1.76 and arm 64 5.02.
- Spend: 0.80, 1.62, 2.28, 1.01 and 1.36 core-h; simulator line **66.63 of 405** with M2.

**The projection of the counted runs, redone on the lifecycles of record (ticket 6.2's gate; `sim/k316_projection2.py`, `pilot/lifecycle-seconds.tsv`, `pilot/projection-2.tsv`; core-h). It does not fit the simulator ceiling; no counted request is sent.**

| Script | Cell-seeds | First projection | Now, ratios as measured | Now, no arm below its pilot seconds | Jobs of four hours |
|---|---|---|---|---|---|
| classic | 8,940 | 48.4 | 38.4 | 46.5 | 3 |
| transcriptomics | 8,940 | 170.8 | 197.5 | 197.5 | 12 |
| lipid/metab | 8,940 (7,440 before: the five batch cells are KIT-314's, added with its wrapper) | 40.0 | 71.8 | 73.8 | 5 |
| limpa | 3,300 | 41.9 | 50.1 | 50.1 | 3 |
| all four | 30,120 | 301.1 | **357.8** | **367.9** | 23 |

- **Method.** Per cell: the pilot's seconds outside the arms, the pilot's seconds of each arm it measured times the arm's ratio (lifecycle of record over pilot, on the cells both ran), and the arms first run on the landed head (17, 51, 52, 65 on the declared-batch cells; 31 and 64 on H65) at the lifecycle's seconds; the pilot's occupancy; 0.75 core-h of set-up per four-hour job. A lifecycle is five runs per cell on one runner, so a ratio below 1 may be a faster runner (classic: every arm but 2 and 62); the second column takes no ratio below 1 and is the one the gate reads.
- **Where the 57 to 67 core-h come from.** (1) The after request about doubled: 1.4 to 2.5 s in transcriptomics, 1.1 to 2.3 s in limpa, 1.4 to 4.2 s in lipid/metab (two assays), 1.7 to 1.3 s in classic on a faster runner. That is D6 with its label level, which the first projection put at 10 % of an after request because no head could run it. Arms 62 and 63 cost 2.1 and 1.5 times the pilot in transcriptomics, 2.6 and 2.0 times in lipid/metab. (2) Transcriptomics ran 15 % slower in every arm, the unchanged arm 1 included: arm 61 alone goes from 105.7 to 121.6. (3) Lipid/metab gained 1,500 cell-seeds and its reference arms run the package routes (arm 7 4.5 times the harness arm of the pilot). (4) The arms first measured here (17, 31, 51, 52, 64, 65) cost 12.8; the first projection's whole extrapolated part, D6 and the medians included, was 22.0.
- **Against the ceiling.** Simulator line: 66.63 spent + 367.9 = **434.5** (424.4 with the ratios as measured) against **405**, before any reserve; with the ticket's reserve of 32.2 for re-sends and the correction pass, 466.7. Over by 29.5 without a reserve and by 61.7 with it.
- **The cut order of 6.2 at these rates** (`pilot/projection-2-cuts.tsv`; for the record: the coordinator decided on the first projection that no step is cut): step 1 saves 12.1, step 2 23.2, step 3 49.9, step 4 25.6. Steps 1 and 2 leave 331.0 (397.6 with the spend, no reserve); steps 1 to 3 leave 281.1 (347.7, reserve 57).
- **Not a lever I can size:** the reuse of D3's saved estimate in arm 61's decoy request (decided: not used). The decoy request's shuffle is about 62 s per run of transcriptomics' arm 61 on C0 and CR (at most about 26 core-h for the whole request on C0, C3 and CR); how much of it is the repeated count estimate was not measured.
- **This is the coordinator's decision** (ceilings are theirs): raise the simulator ceiling by 65 to 470 and the ticket total by the same to 645 (434.5 and a reserve of about 35), or cut by 6.2's order, or allow the reuse. My recommendation is the raise: the cause is measured, the plan is the one frozen in S5.1, and no scope is cut.

## Stop point before the counted runs (2026-12-05): what is open for the coordinator

State: KIT-314's landing is merged (25635cef7), the run copies re-pinned, the harness items built, the four lifecycles of record passed, the freeze part 1 committed (`predictions.md` S5). No counted request has been sent. Engineering 140.18 of 170; simulators 66.63 of 405; public 0 of 61.

1. **The simulator ceiling does not hold the frozen plan** (the projection above): 434.5 against 405 before any reserve. Nothing counted is sent until this is decided.
2. **A3 for D1 in limpa** (S5.4, the one point of the freeze still marked open): the test's weights make the unscaled standard-error ratio a per-feature number, so the 1e-8 identity cannot hold there. Recommendation: "not checked" for limpa, the median and range reported, the sentence labelled "computed without the weights" as D7's is.
3. **Where the implementation audit sits.** L1 addendum B put it between the freeze and the counted requests; the direction of the landing lists the counted sends before the report "before the Fable implementation audit". Read here as: audit first. To confirm.
4. **Closed since the freeze was written, by the ticket's own rule:** the seed blocks of C1, C7, G4, G6 (S5.1 amended before any counted request; KIT-313's seed table of VAL-617).
5. **Departures the audit should see** (each recorded where it was made): transcriptomics writes no `se` (no standard error of that form); the cells of the coverage table that are "not checked" (S5.2: lipid/metab's A2 D5 by the derivation, 0.86 below 0.90; lipid/metab's D8 and degraded-list marks; limpa's three orders); the batch options' provisional choices (no random-factor reference and no shuffled-data noise value when the batch is among D7's terms; seven draft strings; the classic no-factor repair, confirmed real by E18's base side; no store-level test of the limpa route; T12's base side unobserved).
6. **Still to write, in this order after the answers:** the scorer of the counted rows (before the first counted row is read); the counted shard plan; freeze part 2 (before the first public request).
7. **Staging moved by two ledger rows (VAL-630, VAL-631) since the merge; KIT-318 is not merged.** No merge was made for them. The D7 noise-term paragraph is marked "as of 0.9.1's kernel" when KIT-318 lands.

## On-disk audit F-01 and F-03 (coordinator, 2026-12-05; `tickets/kit/audits/AUDIT-ONDISK-20261205.md`; predictions E14 and M1)

**F-01, bounded item.** On a managed proteomics session the diagnostics must never be computed in the application. Files: `R/mod_omic_norm_ruv_diagnostics.R` (`registerProtNormRuvDiagnosticsRequests` alone) and one test added to `test-kit316-ruv-diagnostics-panel.R`. Exit: the fail-first pair of E14 as predicted.

- **What was wrong.** While another module's action held the application the route gave no runner, and a request with no runner is computed in process: the whole state read in the application and, for "Compute", an unbounded computation there. Copied from the tab's figures dispatcher, whose in-process fallback is a much lighter drawing.
- **Repair.** The runner is the worker's whenever the session is managed. While the application is held the observer requests nothing, leaves the head unrequested and looks again after 500 ms; "Compute" waits the same way (one waiting request, however often it is pressed). The in-process route is the unmanaged session's alone.
- **Engineering choice (mine).** The application's `active` field is a plain field, not a reactive, so "once it is free" needs a timer; I used `shiny::invalidateLater`, which the managed step uses to poll its worker. The timer runs only while the normalisation tab is shown and the application is held, or while a "Compute" is waiting. The audit's other option (wait for the next commit to advance `state_update_trigger`) would not request after an action that commits nothing.
- **Not changed.** The shared frame's route (one runner queues every tab's actions there); `requestOmicNormRuvDiagnostics`; no text. While the requests wait the section shows what the head holds, as before a request is delivered; no "waiting" sentence was added (a user-facing string would be the owner's).
- **Result (run 47493305761, as E14 predicted).** Head 32f91410d: the panel file 552 expectations, none failed. Base + file (the tree of c5e9531fb with this test file): the 538 earlier expectations pass and the new test fails in 10 of its 14; while the application is held its probe records `computeWorkflowDiaRuvDiagnosticsAction` and `readWorkflowExecutionComponents` in the application, and once the application is free nothing is queued. So the test fails first on the commit the audit read, and on the head it shows both closure points: nothing computed or read in the application while it is held (also after "Compute"), and the requests queued once it is free (the stage's two parts and the analyst's "Compute", three worker actions, queued once).
- **What the probe does not show.** It is a `testServer` probe with a stub runner and a stand-in application: it shows what the module asks for and when, not a live worker run of the queued requests, and not the tab in a browser.
- **F-02** (supplied lists in request parameters, 64 KiB) is the coordinator's decision and is not touched here; this ticket's request carries `control_ids` the same way the RUV step's does.
- **Open merge item (coordinator, 2026-12-05; no action now).** A repair on origin/ondisk-f02 (not merged, under audit) changes how supplied identifier lists reach the worker: in `runWorkflowAction`, `protected_features` and `ruv_control_ids` are saved as owned tables and passed by reference with their sha256, exempt from the 64 KiB parameter limit; the two names are listed in `WORKFLOW_SUPPLIED_LIST_PARAMETERS` (`R/utils_workflow_execution.R`). This ticket's diagnostics request carries `control_ids`, the same kind of list. **Whichever of kit-316 and ondisk-f02 merges second must add `control_ids` to that list and add a managed-session parity test of the diagnostics with 2,000 identifiers.** Not done here: the list does not exist on this branch.
- **Update (coordinator, later the same day): ondisk-f02 is in staging (499bdf5a); done on this branch, not yet run.** origin/v0.9-staging 3c77d97e9 merged (448269905, no conflict); `control_ids` added to `WORKFLOW_SUPPLIED_LIST_PARAMETERS`; one test added to `test-kit316-ruv-diagnostics-panel.R` after P1 of `test-ondisk-f02-request-path.R` (a managed lipidomics diagnostics request with 2,000 control ids: the worker's request file holds the saved list, its hash and count and no identifier; the product equals the in-process one). **Written without R and not run: the engineering line does not hold the fail-first pair (prediction E16, about 1.9 core-h).** It is the first test that runs the diagnostics action through the worker's entry point.
- **Result (run 47509105553, head 45155279f against base + file cf77379b6; as E16 predicted, one count apart).** Head: the panel file `ok`, 565 expectations (566 predicted: the new test holds 13, I counted 14), none failed. Base + file: 553 passed and 1 error, in the new test alone, at submission: "unsupported execution parameters" from `validateWorkflowActionParameters`, the 64 KiB bound. The two `test-ondisk-f02-*.R` files are `ok` on both sides (34 and 38 expectations). The worker's entry point ran the diagnostics action from the saved list on the first run; the product equals the in-process one. 2.05 core-h, engineering line at 125.73 of 170. The open merge item is closed.
- **The files not repeated in E15 (run 47509108069; as E17 predicted).** Head only, seven files in three shards. `test-prot-norm-core.R` 1503 passed and 387 failed, `test-gui-entry-proteomics.R` 77 and 116, `test-prot-ruv-factors-in-model.R` 309 and 3: in each the failing tests are those of E13 on the base record (506 entries with the same file, test and kind). `test-kit129-run-path.R` `ok`, 831 and 1 skipped; `test-kit200-prot-da-no-value-proteins.R` 538, `test-trx-ruv-designs.R` 373, `test-workflow-analysis-record.R` 353, all `ok`. The supplied-list transport and the F-01 repair changed nothing in these files. 8.43 core-h; engineering 134.16 of 170.

**F-03, bounded item.** One runner measurement of the action after a run, both parts, at the KIT-086 large size, beside the RUV step; script `sim/k316_action_memory.R`; prediction M1.

**F-03, result (run 47493307915, head 32f91410d; one process on a 4-core runner, lipidomics route, 200 samples, two assays of 20,000 features, generated data).**

| Step | Seconds | Resident MB at the reset | Resident peak MB | R's own peak MB | Statuses |
|---|---|---|---|---|---|
| Project and the state before the run | 21.5 | 877 | 933 | 791 | ok |
| RUV step (supplied controls, k = 1) | 1705.4 | 933 | 1892 | 1738 | ok |
| Diagnostics after the run, cheap part | 21.2 | 1848 | 2357 | 1771 | D5, D6, D7 `ok`; D2 `not_declared` (both assays) |
| Diagnostics after the run, shuffle part as the tab asks | 18.1 | 2187 | 2480 | 1651 | D3, D4, D8 `ok` (both assays) |
| Diagnostics after the run, shuffle part as "Compute" asks | 18.0 | 2161 | 2539 | 1567 | D3, D4, D8 `ok` (both assays) |

- **Against the audit's rule ("no code change unless the action peaks above the step it explains"): it does, in resident memory.** The three diagnostics steps peak at 2.36 to 2.54 GB resident; the RUV step beside them peaks at 1.89 GB. In R's own accounting they are about level (1.77, 1.65 and 1.57 GB against 1.74 GB). **Nothing is changed; this is the coordinator's to decide** (M1's rule).
- **What the figures do and do not say.** Each diagnostics step starts with 1.85 to 2.19 GB already resident, where the RUV step started with 0.93 GB; over its own start a diagnostics step adds 0.29 to 0.51 GB and the RUV step added 0.96 GB. The script cannot tell whether the higher start is live objects the process still holds after the run or memory R had freed and not returned to the system (it did not record R's used memory at the reset). In a worker that runs both in one process, as here, the resident peak is the one the slice sees.
- **The question the audit asked** (may the "after" stage be refused at this size where the run succeeded): not at this size in this measurement. Both parts completed, in about 20 seconds each, at a resident peak of 2.5 GB, against a worker slice of 16 GiB.
- **Not as M1 predicted, one point.** I predicted that the tab's shuffle part would be above the automatic size limit and return a size status. It returned D3, D4 and D8 `ok` in 18 seconds, as did "Compute". By reading the code: the run saves its count estimate also beside a manual k (`R/utils_workflow_omics_declarations.R:1427-1429`), and with a saved estimate of the same matrix the part repeats no shuffle at any size (`R/func_ruv_diagnostics.R:1028-1039`). The script did not record `saved_estimate`, so this is the reading of the 18 seconds, not a measured fact. It follows that **the peak of a fresh shuffle inside the diagnostics action at this size was not measured**: that happens before a run ("Compute" above the size limit) or after a run that saved no estimate. The same shuffle (`estimateRuvFactorCount`) is what the RUV step ran here, inside its 1705 seconds and its 1.89 GB.
- **Seen beside it, not this ticket's:** the RUV step took 28 minutes at this size with k given by hand; by the same reading, most of that is the count estimate it computes beside a manual k. Recorded, not touched.
- 2.71 core-h, on the simulator line. A valid result; not re-run.

**F-03, second measurement (run 47509303683, head 874291992; prediction M2; the same script extended, the same data, seed and size; nothing changed for it, the implementation audit judges F-03).**

| Step | Seconds | Resident MB at the reset | Resident peak MB (over its start) | R in use at the reset, MB | R's own peak MB (over its start) | Statuses (both assays) |
|---|---|---|---|---|---|---|
| Project and the state before the run | 25.3 | 881 | 932 (+51) | 463 | 791 (+328) | ok |
| Diagnostics before the run, cheap part | 14.6 | 932 | 1371 (+439) | 537 | 999 (+462) | D5 `ok`; D1, D2 `not_declared` |
| Diagnostics before the run, shuffle part as the tab asks | 2.4 | 1081 | 1411 (+330) | 487 | 930 (+443) | D3, D4 `not_computed_size` |
| Diagnostics before the run, shuffle part as "Compute" asks | 1843.7 | 1127 | 2054 (+927) | 487 | 1499 (+1012) | D3, D4 `ok`, no saved estimate |
| RUV step (supplied controls, k = 1) | 2054.4 | 1772 | 2288 (+516) | 688 | 1880 (+1192) | ok |
| Diagnostics after the run, cheap part | 23.8 | 2103 | 2295 (+192) | 693 | 1737 (+1044) | D5, D6, D7 `ok`; D2 `not_declared` |
| Diagnostics after the run, shuffle part as the tab asks | 20.1 | 2295 | 2538 (+243) | 694 | 1467 (+773) | D3, D4, D8 `ok`, saved estimate |
| Diagnostics after the run, shuffle part as "Compute" asks | 20.7 | 2289 | 2405 (+116) | 694 | 1446 (+752) | D3, D4, D8 `ok`, saved estimate |

- **Against M2's predictions: as predicted.** Eight steps, each with a status; the resident reset took at each. Before the run the tab's shuffle part returned the size status in 2.4 seconds and computed no shuffle. "Compute" before the run ran a fresh shuffle (`d3_saved_estimate=FALSE`) in 1844 seconds (800 to 2600 predicted). After the run both shuffle requests read the saved estimate in about 20 seconds. The RUV step took 2054 seconds (1705 in M1; "about" was predicted, no range) and peaked at 2.29 GB resident from a start of 1.77 GB (1.89 from 0.93 in M1).
- **The fixed reading, first question (live objects or freed memory).** R held 688 MB in use at the reset before the RUV step and 693 to 694 MB at the three resets after it: 5 to 6 MB more. The resident figure at the same resets is 1772 MB before and 2103 to 2295 MB after: 331 to 523 MB more. So the higher resident start of the after-stage steps (M1 and here) is memory R had freed and the process had not returned to the system, not objects the process still holds.
- **Second question (a fresh shuffle inside the action).** It peaked at 1499 MB in R's own accounting and 2054 MB resident; the RUV step beside it at 1880 and 2288 MB. A fresh shuffle inside the diagnostics action is below the step it explains on both measures, and takes about as long (1844 against 2054 seconds: both run the same count estimate once per assay).
- **Where a diagnostics step is above the RUV step.** In resident memory only, after the run: 2295, 2538 and 2405 MB against 2288 MB (by 7, 250 and 117 MB), each from a start that is already 2103 to 2295 MB of which R uses 694. In R's own accounting every diagnostics step is below the RUV step (at most 1737 against 1880 MB).
- **Seen beside it.** R's memory in use at the reset rose from 487 MB to 688 MB across the "Compute" before the run, and stayed there (693 to 694 MB) after the RUV step: about 200 MB stays held once a shuffle part has completed. The script does not say which object; not followed up (no code change for F-03).
- 5.29 core-h (job 78.5 minutes; 4.7 projected), on the simulator line. A valid result; not re-run.

## Simulator lifecycle, timing and timing-only pilot (prediction L1 and its addendum A; coordinator's direction, 2026-12-05)

**Status of this evidence.** Run on kit-316 with origin/v0.9-staging 53ab6227 merged and without KIT-313 and KIT-314 Part B, blind (`K316_REDACT=1`): not counted evidence, not the lifecycle of record for arms 64 and 65, D6 and the batch options, and no magnitude of section 5 is derived from it. The section-5 freeze is still owed and waits for the two merges. No counted request and no public request was sent. Run copies: `sim/k316_s1.R` to `k316_s4.R` on `k316_common.R` (the KIT-313 scripts and KIT-314's wrappers read at their pins, never edited); requests and results per run in `runs.tsv`, minutes per job in `spend.tsv`; tables in `pilot/`.

**Parse check** (run 47438624508; again as the first script of run 47446839100): the 8 R files parse; the four dry runs apply 27, 22, 23 and 17 edits and the patched texts parse.

**Lifecycle** (5 runs per cell, seeds 9101 to 9105; cells C0, CR, T025, R6N12, S8, BN, BA; parts: complete, the unpatched script's fingerprints, forced failures, forced timeout, unknown cell):

| Script | Run | Checks | Result |
|---|---|---|---|
| limpa | 47441913738 | 69 of 69 | as predicted |
| transcriptomics | 47441917004 | 69 of 69 | as predicted |
| lipid/metab | 47441921958 | 70 of 70 | as predicted; the unpatched script's identity check of the shared kernels did not stop on this head |
| classic | 47441909199 | 55 of 69 | not as predicted, instrument defect: every arm 61 row crashed. The lifecycle-only comparison called `sweep`, which the classic script defines as a local function of its run. Corrected in the run copy (`base::sweep`); no package code involved |
| classic, re-send 1 of 3 | 47446839100 | 69 of 69 | as predicted |

In every script: arm 61's D2 and D5 and arm 62's D7 equal the direct calls of the statistics with difference 0; C0's and S8's data fingerprints equal the unpatched KIT-313 script's; T025, CR and R6N12 realise their settings; BN and BA are `aliased`; a run of 15 features ends `ok` with D3 and D4 `not_computable`; a forced error in arm 62 gives one crashed row and nothing else; a deadline of 0.002 s gives `ok` rows with `timed_out` for D3, D3 with the batch removed and D4 while D2 keeps its status; an unknown cell stops at the start.

**Timing of the diagnostics** (ticket 5.2; runs 47441930307 and 47441926223; `pilot/k316-timing.tsv`; one core, reference BLAS, R's own peak):

| Size | Cheap request | Estimate, 200 shuffles | Shuffle request, two variants | Automatic request | D7 | D8 | Peak |
|---|---|---|---|---|---|---|---|
| 1,000 by 12 | 0.2 s | 6.7 s | 7.5 s | 6.3 s, `ok` | 0.6 s | 0.1 s | 1.1 GB |
| 20,000 by 100 | 3.8 s | 400 s | 782 s | stopped at 300 s, `timed_out` | 1.0 s | 1.0 s | 1.4 GB |
| 20,000 by 500 (20 shuffles) | 15.0 s | 639 s for 20 | 12,785 s scaled by 10 (not a measurement) | not attempted (above the size limit) | 3.0 s | 14.1 s | 2.3 GB |

So at the size limit itself (20,000 by 100) the automatic shuffle part does not finish inside the 300 s deadline and shows `timed_out`; the requested one takes 13 minutes; at 20,000 by 500 a requested one would take about 3.6 hours by the scaled figure.

**Pilot** (20 runs per cell, seeds 9101 to 9120, arms 1, 2, 7, 8, 61, 62, 63; 23 requests; `pilot/pilot-seconds.tsv`): every request exited 0 and finished; the redaction held in every row.

| Script | Cells | Seconds per run, all arms | Arm 61 | Arm 62 | Arm 63 | One shuffle request | Peak, new arms |
|---|---|---|---|---|---|---|---|
| classic | 27 | 9 to 26 (median 17) | 2 to 9 | 1 to 6 | 1 to 11 | 0.8 to 4.9 s | 0.9 GB |
| limpa | 9 | 17 to 58 (median 37) | 7 to 23 | 1 to 3 | 5 to 39 (D8 through the route's kernel: 2 to 17 s per list) | 5.8 to 11.3 s | 0.9 GB |
| transcriptomics | 27 | 21 to 107 (median 57) | 11 to 87 | 2 to 5 | 3 to 11 | 9 to 57 s | 1.8 GB |
| lipid/metab | 22 | 8 to 24 (median 14) | 2 to 7 | 1 to 6 | 2 to 11 | 0.7 to 2.2 s | 1.1 GB |

Not as predicted, one point ("no crashed row"): **BP50, run 9113** crashed in arm 7 and arm 62, in classic (run 47449825947) and in transcriptomics (47446319582) alike. KIT-314's 50 % relabelling left a single batch level at seed 439113 (`decl_levels` 1, `k_limit` missing), and KIT-314's guard `k > k_limit` then stops with "missing value where TRUE/FALSE needed" instead of treating the layout as not declared. Arm 61 of that run completed. This is KIT-314's harness, not this ticket's code, and not a timing failure; with 6 of 12 labels moved it happens when the six are one whole level (2 of the 924 draws when the true batch is six and six; the same draw in both scripts, since the seed is the same). At that rate a block of 300 counted BP50 runs meets it with probability about one half, and KIT-314's own BP50 runs can meet it too. For the coordinator: KIT-314's implementer should know; how such a run is counted here belongs to the section-5 freeze. Refusals: BM's arm 7 and arm 62 in classic, all 20 runs (k = E above the limit beside the batch: designed).

**Projection of the counted simulator runs** (ticket 6.2's gate; arithmetic in `sim/k316_projection.py`; core-h). The table is the first projection, with two-hour jobs (`pilot/projection.tsv` and `pilot/projection-cuts.tsv` at commit 9d82f715e; `K316_JOB_CORE_H=8` reproduces it); the files now hold the four-hour version the coordinator decided on (below):

| Script | Cell-seeds | Reference arms and shared work | Arm 61 | Arm 62 | Arm 63 | Not measurable on this head (extrapolated) | Idle cores | Job set-up | Total | Ticket's prior |
|---|---|---|---|---|---|---|---|---|---|---|
| classic | 8,940 | 13.5 | 11.2 | 6.7 | 8.9 | 4.6 | 1.2 | 4.5 | 50.6 | 60.8 |
| transcriptomics | 8,940 | 24.2 | 105.7 | 7.0 | 11.4 | 10.0 | 3.9 | 15.8 | 178.3 | 55.4 |
| lipid/metab | 7,440 | 7.4 | 6.4 | 5.9 | 10.9 | 4.4 | 2.7 | 3.8 | 41.5 | 84.9 |
| limpa | 3,300 | 3.1 | 12.9 | 1.8 | 16.4 | 3.0 | 2.6 | 3.8 | 43.4 | 29.7 |
| all four | 28,620 | 48.2 | 136.2 | 21.4 | 47.6 | 22.0 | 10.4 | 27.8 | **313.9** | 230.8 + 73.4 for the new arms = 304.2 |

Extrapolated and labelled as such (KIT-313 and KIT-314 Part B are not on this head): arm 31 as arm 8 and arm 64 as arm 62 on H65; arm 51 as arm 1, arms 52 and 17 as arm 7 and arm 65 as twice arm 62 on the six declared-batch cells; D6 as 10 % of the after requests; the three medians per reference arm as one more arm 1. Idle cores: the measured ratio of script seconds times four to the sum of the run seconds (1.02 to 1.08). Job set-up: 0.75 core-h per job (the pilot's measured mean: 10.5 minutes of set-up, plus plan and results), one job per 8 core-h of work; with jobs of 16 core-h the total is 301.1. The reference arms cost a fifth of the prior; the new arms cost 205.5 against the prior's 73.4, and one arm in one script is half of that: arm 61 in transcriptomics, where one shuffle request on 5,000 genes takes 9 to 57 s and C0, C3 and CR (500 runs each) make it twice.

**Against the ceilings.**

| Simulator line | core-h |
|---|---|
| spent: parse 0.9, lifecycle 6.2, timing 5.1, pilot 32.8 | 45.0 |
| counted runs as planned in 5.3 | 313.9 |
| still to run before them on the merged head: the lifecycle again, and a pilot of the arms not measured here (allowance) | 11 |
| the ticket's reserve (re-sends, H65 on head B, one correction pass) | 32.2 |
| **total** | **402** |
| ceiling | 355 |

The projection is above the simulator ceiling by 47 core-h (by 15 without any reserve), so by the ticket it goes to the coordinator before any counted request. The cut order of 6.2 at the measured rates (`pilot/projection-cuts.tsv`): step 1 saves 9.9, step 2 19.0, step 3 41.3, step 4 22.3. Steps 1 to 3 bring the total to 332, inside 355 with the reserve whole; steps 1 and 2 alone leave 373. Against the ticket total of 495 (79 + 355 + 61): engineering spent 70.3 with the merged-head pass still to run (16 to 43 by the ticket's arithmetic), simulators 402, public 61 unspent, in all 550 to 577 without a cut (the total with the engineering ceiling raised to 124 is 540) and 480 to 507 with steps 1 to 3.

**Decided by the coordinator on this projection (2026-12-05):** the simulator ceiling is raised from 355 to **405** core-h and the ticket total from 495 to **580**; no step of 6.2 is cut; the counted requests use four-hour jobs; the reuse of D3's saved estimate is not used. With four-hour jobs the counted runs project to **301.1** (`pilot/projection.tsv` as committed now; job set-up 15.0 instead of 27.8; the cut table at that job length saves 9.5, 18.2, 39.6 and 21.3 and is kept for the record only). The simulator line is then 45.0 + 301.1 + 11 + 32.2 = **389.3 of 405**, and the total 70.3 + (16 to 43) + 389.3 + 61 = **537 to 564 of 580**. A four-hour job with its set-up is about 250 of the 300 minutes a job may take; the shards of the counted requests are cut so that the expected work of a job is at most 3.75 hours.

The lines of 6.2 that this stage overran: lifecycle with the timings 11.3 against the allowance of 4.0 (five lifecycle jobs and two timing jobs, each with ten minutes of set-up; the timing at 20,000 features alone is 55 minutes of script); pilot 32.8 against the prior of 13.8 (15.3 of work, 17.5 of set-up for 23 jobs: the price of the sharding the coordinator asked for: the longest pilot job took 28 minutes, where transcriptomics in one job would have taken about 2.4 hours).

**A saving that cuts nothing, not taken (it changes the run copies and needs the merged-head lifecycle):** on C0, C3 and CR arm 61 makes the shuffle request twice, once per declared layout, and the second repeats the estimate of D3 on the same matrix; the product accepts a saved estimate for a matrix. Reusing it would save about half of the decoy request, about 14 core-h over the four scripts by the pilot's seconds. Not verified.

**Deviations of this stage** (beside those L1 states):
- The blind statement of L1 was not exact in one place: the unpatched lipid/metab script prints its own sharing check of the shared kernels (C0, run 1: the k recorded and applied per assay and row counts) to the console, and the console is uploaded with every script (in the lifecycle: the `.out` files of its parts). The meta file holds only the names of the checks with TRUE. One k of a run that is neither a pilot nor a counted seed was therefore visible (4 in both assays). No diagnostic value, measure or pilot-seed k left the runner. Accepted and recorded by the coordinator (2026-12-05); for the merged-head requests the run copy does not print the table under `K316_REDACT` and the lifecycle keeps the unpatched script's console on the runner (below).
- The pilots were sent per script when that script's lifecycle had passed (transcriptomics, lipid/metab and limpa before the classic re-send), not after all four.
- The parse check before the classic re-send ran as the first script of the same request, not as a request of its own; the pilots of the unchanged run copies rest on the parse check 47438624508.
- `k316_lifecycle.R` gained a table of the crash lines of arms 61 to 65 with digits masked, after the classic failure could only be found by reading the patched text.
- Shards: one request per about ten minutes of expected work (23 pilot requests), not one per cell.

## The correction pass after the implementation audit (AUDIT-KIT-316-impl-20261205, findings I-01 to I-14; ledger VAL-637; one pass; predictions CP)

No counted request has been sent. What each finding got:

**I-01, the DIA-limpa D8 path (repaired).** Cause, confirmed by test and not assumed: a row subset of a base data frame keeps its row names, and `computeRuvCovariates` moves the id column to the row names of a table that must have none; the kernel of `diaRuvDiagnosticsRunInputs` handed it such a subset, every factor estimate of D8 was refused, and D8 was `not_computable` on every limpa run. The kernel now resets the subset's row names (as `computeProtRuvModelFactors` does for the same call). `computeRuvCovariates` is not edited.
- **Departure from VAL-637 (1), for the coordinator.** The ruling gives the count estimate on that path the size limit and deadline of ticket 3.7. The estimate is instead no longer on the path: the kernel called `computeDiaRuvCovariatesByRule`, which estimates the count beside a user's k (two shuffles per D8, outside any limit); it now calls the step's own factor estimate (`computeRuvCovariates`, the call the by-rule function makes) with the run's k and the supplied list. Reason: ticket 3.7 says D8 is two factor estimates and repeats no shuffle, and no RUV compute function may be edited to carry a limit. Consequence: the by-rule function's check of k against the half list is not applied in the kernel; D8's own limits (at least 50 usable controls, so 25 per half, and k at most 5) stand in its place, and a refusal of `computeRuvCovariates` (more than k controls needed) still reaches D8 as `not_computable` with its reason.
- Tests: the limpa route test runs the limpa step on a store with a supplied list and asks D8 through the action (`ok`, 60 usable, halves 30 and 30, no count estimate computed); it also shows the cause directly and that the kernel on the whole list reproduces the run's factors.
- Simulator: arm 63 of the limpa run copy uses the same kernel as the package now; D8's reason travels as a status (`<assay>.d8.reason.status`, digits masked under the redaction); the lifecycle fails on a cell whose D8 is never the expected status or is ever `not_computable`.

**I-02, D8 through each route's own kernel.** Two further route tests after a supplied-controls run: classic proteomics (`computeProtRuvModelFactors` on the state's table) and transcriptomics (`trxRuvFactors` on the entered state's counts). Lipidomics had its test (E16); metabolomics shares that builder (`omicsRuvDiagnosticsRunInputs`, `ruvDiagD8Kernel`). Each asserts D8 `ok` with the list's size and halves, D3 `ok` from the saved estimate, and that no count estimate without a batch term is computed (with a declared batch the batch variant of D3 is a fresh estimate by design, also after a run).

**I-03, scorer, gate, shard plan, comparator.** Predictions CP-S: `sim/k316_score.py` (the readings it fixes are listed there), the instrument gate (T7's identity; judged blind in the run copies of classic and lipid/metab as `t7.gate.status`; as first built it compared two medians and did not hold, and it is now judged per feature and read by the scorer: CP-G in "Runs of the correction pass"), `pilot/counted-plan.tsv` (42 jobs, 382.1 core-h) from `sim/k316_counted_plan.py`. CR's run count follows from the plan (every job passes one count twice). T05's and T1's strengths: the lifecycle reads T025's; the three cells differ by one number of the same table line in each run copy (classic: `T025 = list(strength = 0.25), T05 = list(strength = 0.5), T1 = list(strength = 1)`; the same three numbers in the other three), and every counted row carries its realised `strength` in `gen`, which the scorer's reader keeps; not re-run.

**I-04, the freeze as the ticket reads.** Predictions CP-A.

**I-05, the run order: what is true (this replaces the wording of the earlier sections "For the coordinator's eye" and decided item 9, and corrects VAL-628 (4)).**
- On lipidomics, metabolomics and transcriptomics the Run button is **disabled** with the busy label and a press is **refused** while the diagnostics requests occupy the omic's runner: on tab entry and again after every run. On proteomics the diagnostics requests are the worker's as well (F-01); what its Run button does during them is not read by a test here and is not claimed.
- The 300 s deadline of the automatic shuffle part is **per assay** (two assays: up to 600 s).
- **The automatic size limit is lowered** (`RUV_DIAGNOSTICS_AUTO_SIZE`; the number and its basis are in "Runs of the correction pass" below, set by the rule committed in CP-T before the timing grid was read). Above the limit the entry reports the size status and "Compute" remains.
- Below the limit a request can still outlast the deadline on a shape the grid marks (few samples, many features); it then shows `timed_out`. **Limit:** after `timed_out` there is no "Compute" control (ticket 3.7 offers it for the size status only).
- **D8 is outside the in-function deadline** (it is two factor estimates and no shuffle; on limpa it no longer estimates a count).
- **"Compute"** holds the runner up to the worker's 1,800 s; at the KIT-086 size a requested shuffle took 1,844 s in process (M2), so a worker would be stopped there and the failure logged. **Limit**, not changed.
- Tests: `test-kit261-norm-run-button.R` now pins where the diagnostics operations stand in G2 and G3 (the first two and the last two of the worker's operations) instead of removing them, and a new test drives "Compute" in the application on lipidomics: the size status on entry, Run disabled and a press refused while Compute runs, a failure at the worker logged with the statuses unchanged and the button enabled again, a second Compute computing, then a run.

**I-06.** The full pass with R CMD check on the final tree, with base sides: "Runs of the correction pass".

**I-08, F-01 residuals.** A request dropped because another action failed now unsets the head key, so the state is requested again at the next look (`requestOmicNormRuvDiagnostics`; the F-01 test reads the callback). **Limits recorded:** nothing is logged for a dropped request (a new line would be a user-facing string and would move stored logs); the closure test uses a stub runner, the worker's entry point is exercised on lipidomics (E16, and the new Compute test); of the ten dependents files of run 47500766157 `test-prot-05c-norm-module-seams.R` ran no expectation and 05b and 05d skipped 22 and 10; the F-01 fail-first base was c5e9531fb plus the test, not the head less the repair.

**I-09, F-03 wording.** "Above the RUV step by 7 to 250 MB in resident memory" is **M2 only** (2,295, 2,538 and 2,405 against 2,288 MB). In **M1** the three diagnostics steps were **465 to 647 MB** above it (2,357, 2,480 and 2,539 against 1,892 MB). Limits of the closure: the lipidomics route only, k = 1, no declared batch (D2's set level and the two-variant shuffle not exercised), no technical replicates, one R process in sequence and not a worker per action; about 200 MB stays in use after "Compute", unexplained.

**I-11, batch options (behind test features).** D1's cost sentence now carries the existing label `diag_d7_unweighted` after it on the unweighted (limpa) route; no new string. **Limits, to settle before the batch options are offered without test features:** transcriptomics' D1 cost sentence is unlabelled (its test has no standard error of this form); after `groups_all_features_batch` D7 shows no random-factor reference and no shuffled-data noise value, so the noise number stands without the comparator K-10 asked for.

**I-12, criteria without fail-first evidence or a test (limits, not repaired).** T12's base side is unobserved; T11's whole-journey replay through `replayWorkflowAnalysisRecord` is not tested; T13's managed half is a stand-in except on lipidomics; T9's guard does not cover the proteomics run settings. Now tested: "Compute" in the application (I-05). The seeds of `d5-detection-derivation.txt`, missing from the output: its nine rows, in order, used seeds 1 to 9 (the script's last argument).

**I-13, divergence from `conventions/R-shiny.md`.** An unmanaged session computes both parts in the GUI process on tab entry, up to 300 s per assay, where the convention asks for `ExtendedTask`. By design (on-disk audit: conforms): the managed session is the shipped configuration and the worker is its runner; the unmanaged route is the test and script route. Whether any shipped configuration is unmanaged is the coordinator's to confirm; none is known here.

**I-07, I-14.** Confirmations; nothing to change. I-14's suggestion is the plan's first send (one transcriptomics job).

**I-10, the pin and the ledger rows owed.** The freeze, the run copies and the scorer are pinned by a pushed commit before any counted request (hashes in "Runs of the correction pass"). Rows for the coordinator to add:
1. The pin: the commit and the sha256 of `predictions.md`, the run copies and the scorer.
2. The earlier ceiling changes from which VAL-628 and VAL-633 start: engineering 79 to 124 core-h, simulators 355 to 405, the ticket total 495 to 580.
3. The label seed 20261205 and rule L case (iv): 999 arrangements drawn and the observed one counted with them (1,000).
4. D2's share: the share on the features measured in every sample, read against the level drawn on the same features.
5. P-R13's denominator (`pair_missing`).
6. The BP50 counting rule: a relabelled layout left with one batch level is counted, class "not applicable", never redrawn.
7. Lipid/metab's A2 for D5 "not checked" by the derivation (0.86, below 0.90); with CP-A, its order of D5 stays checked.
8. Ticket section 7's rows: the diagnostics and their one frame; the references and the scale; the validation design; the product carrier.
9. The readings fixed by the scorer (CP-S 1 to 5) and the gate as CP-G has it (per feature, on the features measured in every sample), with the answer to the comparator question of CP-G.
10. This pass's departure on I-01 (the count estimate removed from the D8 path instead of limited) and the new automatic size limit with its basis.

**Draft strings.** This pass adds no string and changes none; the list below stands.

### Runs of the correction pass

**CP-T, the timing grid (run 47525383089, `pilot/k316-timing-grid.tsv`; simulator line, 6.13 core-h against 4.7 projected).** Seconds of the two-variant shuffle request (a declared batch; one core, reference BLAS), measured and, in brackets, predicted:

| samples | 1e7 | 2e7 | 3e7 | 5e7 |
|---|---|---|---|---|
| 24 | 212 (161) | 434 (321) | 680 (482) | 1,205 (803) |
| 48 | 76 (71) | 156 (141) | 238 (212) | 403 (353) |
| 100 | 43 (40) | 80 (80) | 118 (120) | 197 (200) |

At 12 samples: 194 s for 20,000 features (predicted 133) and 694 s for 60,000 (predicted 400). Every status `ok`.
- **The constant, by the rule committed before the run: `RUV_DIAGNOSTICS_AUTO_SIZE` = 1e7** (it was 2e8). Basis: 1e7 is the largest of the four candidates at which the request ended inside 270 s on all three shapes (212, 76, 43 s); at 2e7 it took 434 s at 24 samples. The predicted outcome was 1e7.
- **The seconds were not as predicted on the shapes of few samples.** Within 30 % at 48 samples (7 to 14 % above) and at 100 (0 to 7 %); at 24 samples 32 to 50 % above, at 12 samples 46 and 74 % above. The three-point description underestimates the cost per feature: the request costs about 10 to 12 ms per feature measured in every sample at 12 and 24 samples (18 ms at 48, 43 ms at 100), so its time follows the number of features more than features times samples squared.
- **Limit that follows, recorded and not repaired (the form of the size rule is the ticket's; for the coordinator).** Below the limit a design with a declared batch and more than about 25,000 features measured in every sample at 12 to 24 samples outlasts the 300 s (seen: 60,000 by 12, size 8.6e6, 694 s) and shows `timed_out`, with no "Compute" control after it; without a declared batch (one estimate) the same happens from about 50,000 such features. Proteomics, lipidomics and metabolomics tables rarely have that many features measured in every sample; transcriptomics after its expression filter can come near the first figure. A rule on the number of features, or "Compute" after `timed_out`, would close it; neither is in ticket 3.7, so nothing was changed.
- **What the lower limit means for the validation.** Every simulator cell is far below it (largest: transcriptomics R6N12, 2.7e6), so no counted run changes. Public units above 1e7 (for example 5,000 features by 60 samples, 1.8e7) get the size status from the automatic request; freeze part 2 must ask for the shuffle part there (`requested = TRUE`, as "Compute" does). To be written into part 2 before any public request.

**CP-F, the fail-first pair (run 47534919712; head c37948d66 against `kit-316-base-file` 527663bbc; engineering line, 3.35 core-h against 5.5 projected).** Head: the three files pass, 1,252 expectations, none failing. Base: 8 failures in the four predicted tests, and the kit261 file and the two I-02 route tests pass on both sides, as predicted.
- **I-01's cause is confirmed by the test.** On the base D8 of the limpa route is `not_computable` with the reason `estimate_refused` and the message "`.data` must be a data frame without row names" (`tibble::column_to_rownames` inside `computeRuvCovariates`, on the row subset). The count estimate was called 2 times on the base and is called 0 times on the head.
- T16 (3 failures): the constant is 2e8 on the base and the 30 by 1,300 fixture is computed. T14 (1): the label after D1's cost sentence is missing.
- **One stated reason was wrong.** The F-01 test fails on the base (1 failure) because the head mark of the dropped requests is not unset; the prediction named a missing `dropped` callback. The test and the side are as predicted, the reason is not.

**CP-L, the four lifecycles (blind; package e7fb2a0da, which differs from the final tree by the constant, its test pin and records: no simulator cell reaches either value of the constant; simulator line, 5.29 core-h against 6.1 projected).**

| script | run | checks | failing | D8 of the supplied lists (arm 63) |
|---|---|---|---|---|
| classic | 47534651130 | 96 | 2 (the gate) | `ok` |
| limpa | 47534653820 | 94 | 0 | **`ok` in 5 of 5 rows on C0, CR, T025, R6N12 and H65, oracle and degraded list** (it was `not_computable` in 25 of 25) |
| transcriptomics | 47534656602 | 93 | 0 | `ok` |
| lipid/metab | 47534659099 | 96 | 1 (the gate) | `outside_validated_size` (5 standards per assay; reason `too_few_controls`) |

- The limpa check rejects a column of `not_computable` (it requires the script's status on at least one `ok` row and `not_computable` on none, per cell and list). No row crashed in any script; the redaction held (`dg` and `se` hold keys alone).
- **The gate as first built did not hold, in both gated scripts.** Classic: `fail` in all 30 runs read (the two medians cover the same number of features and differ beyond 1e-8). Lipid/metab: `sets_differ` in every run, so never `pass`. This was a defect of the gate, found before any counted send; see CP-G.

**CP-G, the instrument gate judged per feature (the one correction of the gate; runs 47539962610 classic and 47539965254 lipid/metab on ccc0d76a1; simulator line).**
- **Cause of the first gate's failure, read in the code and then measured.** The classic script's test (`da`, the package's `runTestsContrasts`) takes its comparisons by `limma::contrasts.fit`. With factors in the model that step is approximate for a feature with a missing value. D7 takes them by `ruvExactContrastsFit` (decision M29), as the shipped in-model test does (`R/func_prot_da_model_stats.R:561`). The two medians of the first gate therefore differed in classic. In lipid/metab arm 7 runs the package's own test, which is exact; there arm 7's `n` was not D7's `features`, so the first gate was never read.
- **The gate now** (`k316T7Gate`, `sim/k316_common.R`): per feature measured in every sample, arm 7's ratio to arm 1 of the unmoderated standard errors against D7's product of the same factors, by feature id, within 1e-8 relative. Status `pass`, `fail` or `none_complete` in arm 62's statuses; the scorer reads it and fails on any `fail` or on a gated script without a `pass`.
- **Result, as predicted.** Both lifecycles: 96 checks, none failing, 395 rows, none crashed.

| script | runs read | features compared per run | largest difference on them | largest difference over all features both sides tested |
|---|---|---|---|---|
| classic | 30 of 30 `pass` | 182 to 313 | 4.4e-16 | 0.12 (R6N12) to 1.27 (CR), per cell |
| lipid/metab | 30 of 30 rows hold `pass`; the lifecycle check reads 29 of them (the runs with D7 `ok` in both assays; T025: 4) | 110 to 222 | 4.2e-16 | 4.4e-16 |

- **What the last column says.** In classic the harness's arm 7 gives, for single features with missing values, a standard error up to 1.27 times away (relative) from the exact one. This is a fact of the classic simulator script's test (KIT-313's base script; unchanged here), not of D7 and not of the shipped test. It bears on ticket 5.4 A3 for D7 in classic, where the comparator is the column `se` of that arm: **a question for the coordinator, below.** The numbers are the largest per cell; the lifecycle does not give the typical size.
- **Two runs without a result before these (VAL-54; re-send 1 of 3 each, VAL-537).** Runs 47537841120 and 47537843692 stopped in the check script with "object 'sizes' not found": a line of the CP-G edit sat after the loop that uses it. No check was written. The line was moved; nothing judged changed. The complete stage's rows of those runs had been written and were read before the re-send (gate `pass` in 30 of 30 runs of each script); this is said in the CP-G addendum, committed before the re-sends.
- **Question for the coordinator (science-bearing; nothing was changed for it).** A3 D7 in classic compares D7's median product with the median moderated ratio of the harness arm (`se_mod` of the column `se`; the mark and the scorer read the moderated one, A1-07). (a) Keep it as ticket 5.1 and the freeze read: the mark then also carries the harness's approximation. (b) Take the comparator from the shipped exact test. (b) changes the classic run copy and the freeze. Recommendation: (a), unchanged and unweakened. If A3 D7 then misses in classic, the gate is the evidence for the attribution: on the features measured in every sample the two agree to 4.4e-16 in every run, so a miss lies in the features with missing values, where the harness's step is approximate. A median of the two on those features alone is not written by the run copies today; adding it would be a new leaf and a change of the freeze, and is not done.

**Presence check (CP-L; `sim/k316_score.py presence` on the rows of runs 47539962610, 47534653820, 47534656602 and 47539965254; `pilot/presence-check.tsv`).** 247 lines, **none absent** among the marks a script checks; the gate holds in both gated scripts (`pass` 30 and 30, no `fail`). 13 lines are marks a script does not check, as frozen: transcriptomics has no `se` column (A3 D1 against arm 51 on S8, BC, BM; A3 D7 on arms 7, 8, 31, 51, 52), and lipid/metab has no D8 value with 5 standards (A3 D8 on four cells, A4 D8 with the degraded list). No leaf was named wrongly; the scorer was not changed for it.

**Simulator line after the lifecycles: 82.18 core-h spent** (66.63 before the pass; grid 6.13; CP-L 5.29; the two runs without a result 2.09; CP-G 2.04). With the counted plan of 382.1 that is 464.3 of 470: **5.7 core-h spare, less than one four-hour job.** A failed counted job that must be re-sent would cross the ceiling; reported for a decision before the counted sends.

**CP-P, the full pass with R CMD check on the final tree, with base sides (I-06; package tree of e67e063b4, equal to c37948d66 outside `docs/`; base v0.9-staging 487b06736; engineering line, 55.26 core-h against about 52 projected).**

| request | run | result |
|---|---|---|
| full pass, 126 files, 5 shards | 47538012342 | 104 `ok`, 22 failed, no time-out, no crash; 29,992 expectations pass |
| base side, the 22 files at 487b06736 | 47538006319 | 22 failed |
| R CMD check, head against base | 47538009418 | 0 errors, 3 warnings, 3 notes on both sides; the 6 findings identical, none only on the head |
| `test-kit247-design-resave.R`, 90-minute limit | 47538015574 | `ok` (190 expectations, 3,784 s) |

- **As predicted.** The 22 failing files are the 22 named before the run and no other. The two KIT-316 files (417 and 700 expectations), `test-kit261-norm-run-button.R` (135) and `test-kit302-psm-import.R` (247) are `ok`.
- **`test-prot-norm-core.R`: 387 failures on the head and 387 on the base, the same failures message for message, none on one side only.** The 50 record and provenance digests that moved against the earlier base are therefore the base's, and KIT-316 moves none. They are also the same as on the earlier head (run 47492537778, before KIT-302 landed), so KIT-302 did not move them: they came with what staging gained before that, KIT-313 and KIT-314. The run does not separate those two tickets.
- **14 of the 22 files fail identically on both sides** (the same failures, message for message): `test-dia-limpa-ruv-rules.R`, the four `test-gui-entry-*.R`, `test-kit127-omics-ruv-factors.R`, `test-kit254-omics-correlation-skip.R`, the three `test-module-ci-trx-*.R`, `test-omic-design-module.R`, `test-omic-enrich-module.R`, `test-prot-norm-core.R`, `test-prot-ruv-factors-in-model.R`.
- **8 files differ between the sides, in the four named classes only** (read failure by failure, by step and field):

| file | on the head only (step and field) | same step and field, other message | class |
|---|---|---|---|
| `test-workflow-operation-registry.R` | 0 | 2 | registered operations (the three `*_ruv_diagnostics`) |
| `test-workflow-omics-declarations.R` | 3 | 1 | registered operations |
| `test-workflow-omics-binding-steps.R` | 1 | 0 | registered operations |
| `test-workflow-trx-declarations.R` | 1 | 0 | registered operations |
| `test-omic-norm-module.R` | 1 (and 1 on the base only: the same registered-output list) | 36 | UI digests (4 `html`) and registered outputs (32) |
| `test-trx-norm-module.R` | 2 | 16 | the worker's operations and notices (2); registered outputs (16) |
| `test-omic-da-module.R` | 6 | 3 | counts of store entries (7), the worker's operations (1), notices (1) |
| `test-omic-summary-module.R` | 8 | 4 | counts of store entries (10), calls (1), notices (1) |

  Where a step fails on both sides with another message, the head's message shows the count or list difference first and then the base's own difference unchanged (for example the same two output hashes of `top_de_genes.tsv` and `transcriptomics_normalized_data.tsv` on both sides). No state, table, existing figure, statistic or output hash differs between the sides in any message read. **Limit:** a UI or outputs digest is one hash of the whole; that the only change inside it is the diagnostics section is shown by the registered-output lists and the panel tests, not by the digest.
- Staging has moved since by ledger rows only (322b4e761; no file outside `docs/` differs from 487b06736).

**Engineering line after the pass: 198.79 of 210 core-h** (140.18 before; pair 3.35; full pass 38.12; base side 9.92; resave 4.93; R CMD check 2.29).

**The pin (I-10).** The freeze, the run copies, the scorer and the shard plan as pushed with this record (the commit that holds this paragraph; its id is in the stop report). sha256:

| file | sha256 |
|---|---|
| `predictions.md` | `3a04f0b5940458d175037e67749b24a0c1faf098e6c5d8975f54cf95a34cc663` |
| `sim/k316_common.R` | `ef2fb4be158b95aed95d3ef9472e30dedab1d0ecfb2cfd565139f005d42358e9` |
| `sim/k316_s1.R` | `cf25e60f2584609d0a81bf1fd588751bca024e4210dd91f9a58d4fd20a5019ef` |
| `sim/k316_s2.R` | `5cb2b0b340114f7b2c3cbff7497ae71ee51e17eab1ca307c95021ebea8eba9b9` |
| `sim/k316_s3.R` | `8551fb558f41e0c7573b43f95685a9f999dd7e11cec8c98533862798d2145c6e` |
| `sim/k316_s4.R` | `9537fe3a46b6f927e6895dae951ff00d3abfe6c129c4a9c27ffdbc9383d410d8` |
| `sim/k316_lifecycle.R` | `a71e5d6268b453b82443bed0a97720a43378ef7f4abeaa3cb90057e1e9db6e49` |
| `sim/k316_score.py` | `168a31d44c299af96c1cb8c6d46d7e58fb2ecaa4c6ed38d773273272b683e32b` |
| `sim/k316_counted_plan.py` | `ecd937a34250c95f3ca48dfa6d5a0f5830716d41a03b41aa5fe848b89cd372e5` |
| `pilot/counted-plan.tsv` | `6ca3a13b0b900829929bc0ea6c5c20c53b5227eea7198d7181e85362a16ffeee` |

**`predictions.md` after the pin (coordinator's ruling, 2026-12-06).** Addendum CP-H was appended while the first counted job ran and before any mark was opened: the A3 D7 comparisons for lipid/metab arms 8 and 31 and DIA-limpa arms 7, 8 and 31 rest on an approximate standard error, as in classic, and a miss there is attributed first to the features with missing values or to the weights. The pinned text is unchanged at the head of the file (those bytes still hash to 3a04f0b5...4cc663); the whole file now hashes to `667f0e81bc290637d8ac9947cf9f9ba3fe1b6b233bfd6d9be5de5020425380c7`. Counted requests keep naming 5b059bc47; the other nine pinned files are unchanged.

**Limits of the lifecycles of record.** Limpa and transcriptomics ran on e7fb2a0da (runs 47534653820 and 47534656602), before `sim/k316_common.R` changed for the gate; classic and lipid/metab ran on ccc0d76a1 with it. The change reaches the limpa and transcriptomics run copies in one place: `k316SeRatios` has a new argument that they do not pass (its default keeps nothing). They were not sent again (3.4 core-h, against 5.7 spare on the simulator line). The gate's refit adds a little work to arm 62 in every counted run of classic and lipid/metab (the features measured in every sample only); the shard plan's 12 of 16 core-h per job has the room.

### The counted sends (READY for the first send: audit Addendum 1; ledger VAL-647; written before the request `kit316-c-s3-01`)

- **Pin.** Every counted request names package commit 5b059bc47, or a later commit in which the ten pinned files are unchanged.
- **First send: `c-s3-01` alone** (transcriptomics; cells S14 and BM; runs 2001 to 2300; all thirteen arms; no `K316_REDACT`; four cores; 240-minute limit). Projection: 11.46 core-h (10.71 of work and 0.75 of set-up).
- **Rule for what follows (VAL-647 (5), fixed before the send).** Read from the finished job: its core-hours, the row counts and the row statuses per cell and arm. No mark, no value of `dg`, `se` or a measure is opened. Ratio of the job's core-hours to 11.46: at most 1.11, the other 41 jobs go; above 1.11 and at most 1.26, stop for a ceiling decision; above 1.26, stop for a re-cut of the plan. A systematic crash in BM's arms 17, 51, 52 or 65 (never run on BM before) is an instrument defect under VAL-54.
- **No mark is opened until all 42 jobs are in.** Scoring is the frozen scorer's (`sim/k316_score.py`, sha256 in the pin). At scoring the gate's count is compared with the number of runs that have arms 7 and 62 `ok` and D7 `ok` (A1-05).

**The first counted job, `c-s3-01` (run 47554539856 at 5b059bc47; no mark, no value of `dg`, `se` or a measure was opened; the console log was not read).**
- **Statuses.** 4,800 rows, all `ok`. S14: 300 runs (2001 to 2300), arms 1, 2, 7, 8, 61, 62, 63, 300 `ok` each. BM: 300 runs, arms 1, 2, 7, 17, 51, 52, 61, 62, 65, 300 `ok` each. BM's arms 17, 51, 52 and 65, never run on BM before, did not crash once. The events file is empty.
- **Core-hours.** 13.21 (plan 0.03, scripts 13.14, results 0.04) against 11.46 projected: **ratio 1.15** (1.147 on the scripts job alone; the script's own time 11,081 s is 12.31 core-h of work against 10.71, ratio 1.149; set-up 0.82 against 0.75). Per run: S14 38.1 s, BM 109.1 s.
- **Rule (VAL-647 (5)): above 1.11 and at most 1.26, so the other 41 jobs are not sent; a ceiling decision comes first.**
- **For that decision.** The other 41 jobs are projected at 370.66; at this job's ratio they would cost about 427. Simulator line: 95.39 spent, so about 523 at the ratio, against 520, with no room for a re-send; at the plan's own figures 466. The fullest job (`c-s3-06`, 11.99 core-h of work projected) would run about 207 of its 240 minutes at the ratio. This job drew an EPYC 7763 runner; the transcriptomics lifecycle of record (whose seconds scale the projection) ran on an EPYC 9V74, and the pilot's shards on a mix of five processor models. One job cannot say whether 1.15 is the pool's mean or its slow end.

**The coordinator's ruling on the ratio (2026-12-06, under VAL-647 (5); written before the 41 requests).** The ratio 1.15 is inside the band. The simulator ceiling is raised from 520 to 540 core-h (about 427 for the other 41 jobs at the ratio, and one re-send of the largest job). The plan stays as it is; the 41 jobs go in parallel, each naming package commit 5b059bc47. A mechanics failure with no result may be sent again under a new name and is recorded (VAL-54); a valid result is never run again. If the spend reaches 540 before all 42 are in, the sends stop. No mark is opened until all 42 are in.

## Pre-merge preparation, 2026-12-06 (a new session; the coordinator's order; no mark opened, nothing scored)

**The counted jobs, all 42 (statuses, row counts and core-hours only; no value of `dg`, `dg_status`, `se` or a measure was read; no console log and no job log was read).** All 42 are in, all with conclusion `success` on the first send, every cell with its full run range (the last three, `c-s1-02`, `c-s3-03` and `c-s3-12`, 32,100, 4,800 and 3,500 rows, all `ok`; `c-s1-02`'s scripts job ran 233 of its 240 minutes). Rows per job, and the core-hours of each job, are in `runs.tsv` and `spend.tsv`. Rows that are not `ok`, all `refused`, none `crashed`: classic `c-s1-03` BM arm 52 600 of 600, BP50 arms 51 and 52 2 of 600 each; transcriptomics `c-s3-06` BP50 arms 51 and 52 1 of 300 each (its events file holds 2 rows); lipid/metab `c-s4-04` BM arm 52 64 of 600 (its notes file holds 128 rows). They are statuses of valid results and are read at scoring, not here. The 41 jobs after `c-s3-01` cost 308.43 core-h against 370.66 projected (ratio 0.83); all 42 cost 321.64 against 382.12 (0.84). Simulator line: 95.39 + 321.64 = 417.03 of 540. No job failed on mechanics; nothing was sent again. Scoring has not started.

**Merge bb5d66bdf: origin/v0.9-staging fb308d45f** (KIT-313 head B, KIT-318, KIT-320, the lipid/metab default of VAL-643 (3), ledger rows). A normal merge with no conflict; eleven files merged automatically (NEWS.md, `R/func_general_ruv_factor_count.R`, `R/mod_omic_norm_panels.R`, `R/utils_omic_gui_config.R`, `R/utils_workflow_analysis_record.R`, `R/utils_workflow_dia_products.R`, `R/utils_workflow_omics_declarations.R`, `R/utils_workflow_operations.R`, `R/utils_workflow_trx_declarations.R`, `R/utils_workflow_trx_norm.R`, `tests/testthat/test-omic-norm-ruv-design.R`). By reading: all 33 merged R and test files parse; no top-level name is defined twice in `R/`. The ten pinned files are unchanged (the sha256 table above holds; `predictions.md` 667f0e81...). Nothing was run: the merged head's first execution is the merge-check pass. The counted requests stay on 5b059bc47.

**The lipid/metab pre-selection (VAL-643 (3): `groups_all_features`, no longer Skip; this replaces "the pre-selection stays Skip" in the sections of 2026-12-05 above, which are left as written).** No `diag_` string, no line of `R/func_ruv_diagnostics.R` or `R/mod_omic_norm_ruv_diagnostics.R` and no NEWS sentence of this ticket names the pre-selection, so no package text changes. Two expectations of `tests/testthat/test-kit316-ruv-diagnostics-panel.R` pinned Skip and are corrected, test-only:
- T12: `omicNormRuvMarkTable(...)$selected` for lipidomics and metabolomics with a declared batch is `groups_all_features` (was `none`); the test's name says so.
- T9 guard: the pre-selection without a held list is `groups_all_features`, and `technical_replicates` with technical replicates (was `none` in both); three comments reworded.
- Not changed: the T9 entries still run the Skip entry, a declared design, the legacy radio and a held list; `test-kit261-norm-run-button.R` sets no design input, so the design choice is NULL (`omicNormRuvDesignChoice`) and its runs take the legacy mode the test sets (`skip`), whatever the pre-selection.
- **Consequence for the ticket's text (hash-pinned, not edited):** T12's "the Skip entry still pre-selected", the dependency note, the row of 3.5 and Q6 of section 12 read Skip. On the merged head the tab opens on `groups_all_features`: D1 to D5 are still what is shown before a run, and a run with the pre-selection now gives D6 to D8 as well. VAL-562 (12) and (14) are superseded on that point by VAL-643 (3).
- **Stored references that follow (not edited; VAL-410):** the lipidomics and metabolomics journey recordings that run the normalisation tab with its defaults now hold the after-stage diagnostics of a `groups_all_features` run and not of a Skip run.

**The D7 noise-term paragraph ("Factor source", in "Engineering verification on this base") describes 0.9.1's kernel.** KIT-318 is now merged: the legacy transcriptomics grid estimates on upper-quartile counts by default (raw counts selectable), so the 1.00 explained there arises only with the raw-counts choice.

**The eight files whose recordings KIT-316 moves** (the table in "Runs of the correction pass") all read stored references (fixtures `kit073-omics-declarations-frozen.rds` and `kit094-characterisation.rds`, and frozen lists, counts and digests in the test files and the checkpoint helper). None is edited on this branch; they are renewed in the VAL-410 re-record on the merged staging head (inventory A6).

## Scoring of the 42 counted simulator jobs (independent scorer and results auditor, 2026-12-06)

Scored exactly as frozen; nothing was changed to obtain a pass. No R, no re-run, no console or job log read. The full report with every figure is `tickets/kit/audits/SCORE-KIT-316-counted-20261206.md` (not in the repository); this section is the record.

**Inputs.** `predictions.md` sha256 667f0e81...380c7 (the pin plus Addendum CP-H) and the scorer `sim/k316_score.py` sha256 168a31d4...3e32b, both verified before any mark was read. The 42 results artifacts (run 47554539856 and the 41 runs 47574224026 to 47574331648): every one at package 5b059bc47, script exit 0, R 4.6.1, all thirteen arms, not redacted. 303,720 rows in 42 row files, 30,120 cell-seeds (8,940 each in classic, transcriptomics and lipid/metab; 3,300 in DIA-limpa), every cell with its full run block, every seed equal to the rule, 0 crashed rows, 670 refused rows. Scorer: `presence` 247 lines, none absent; `score` exit 0, 3,947 lines, output sha256 1e0b50d1...abd66: **145 pass, 17 fail, 10 not decided, 10 not checked**. An independent recomputation of 133 of its lines from the rows (own code) differs in none.

**Gate (CP-G): holds.** Classic 6,843 runs `pass`, 0 `fail`, equal to the number of two-group runs with arms 7 and 62 `ok` and D7 `ok` (A1-05). Lipid/metab 6,992 `pass`, 0 `fail` (6,698 runs with D7 `ok` in both assays, 294 in one).

**Refused rows (valid results).** BP50 left with one batch level: 1 run of 300 in classic and the same run (2219, seed 432219) in transcriptomics, class `not_applicable_one_batch_level`, counted and not redrawn; 0.65 expected per script. BM, arm 52: refused in 300 of 300 classic runs and 32 of 300 lipid/metab runs by KIT-314's limit (k 5 above 4), none in transcriptomics; KIT-314's own counted runs gave 100 %, 8.2 % and 0 %.

**Marks as the scorer prints them** (lipid/metab: positive / negative assay; "nd" = not decided, "nc" = not checked).

| Mark | classic | DIA-limpa | transcriptomics | lipid/metab |
|---|---|---|---|---|
| A1 D2 one-feature law (4 to 6 %) | 4.98 % pass | 4.99 % pass | 4.96 % pass | 4.93 / 5.05 % pass |
| A1 D2 set level, median; share (at most 7.5 %) | 4.7; 4.1 % pass | 5.7; 6.2 % pass | 5.2; 4.3 % pass | 49.3 / 49.8; 50.8 / 51.0 % **fail** |
| A1 D4 decoy column | 4.8 % pass | 6.0 % pass | 4.7 % pass | 45.6 / 45.7 % **fail** |
| A1 D5 oracle controls | 4.8 % pass | 4.1 % pass | 4.3 % pass | 2.3 / 2.2 % pass |
| A1 D3 largest pattern reached by at most 10 shuffles | 4.7 % pass | 11.6 % **fail** | 40.6 % **fail** | 6.1 / 7.0 % pass |
| A1 D6; D7 overlap of arm 7 | 2.0 % pass; pass | 3.0 % pass; pass | 4.4 % pass; not judged | 0.6 / 1.0 % pass; pass |
| A2 D3 (C0); D2, D4 (S8) | 100 % pass | 100 % pass | 100 % pass | 100 % pass |
| A2 D5 (R6N12) | 100 % pass | 93.3 % pass | 100 % pass | nc (81.0 / 80.7 %) |
| A2 D7 arm 64 (H65, runs where arm 31 fails) | nd: 0 failing runs | nd: 0 | description: 0 | nd: 0 |
| A2 D7 arm 7 product above 1.00 (C0, C1) | 0 % pass | 4.4 % pass | not judged | 0 % pass |
| Orders D3, D2, D5, D6 | pass, all four | nc | pass, all four | pass, all four |
| A3 D1 against arm 51 (S8, BC, BM) | pass (1e-15) | nc | nc | pass (0) |
| A3 D3 noise term against D7's | pass; C3 nd (33 runs) | pass; C3 nd (31) | pass, C3 included | pass; C3 nd (23 / 36) |
| A3 D3 overlap against D7's | pass | pass | pass | pass |
| A3 D7 against the moderated ratio, arms 7, 8, 31, 52 | 0.011, 0.012, 0.011, 0.007 pass | 0.019, 0.021, 0.019, 0.017 pass | description | at most 0.029 pass |
| A3 D7, arm 51 (batch alone) | 0.060 **fail** | 0.054 **fail** | | 0.020 / 0.020 pass |
| A3 D8, S3 and R6N12 | pass | pass (R6N12) | pass | nc |
| A3 D8, C3 and CR (at most 0.02) | C3 nd (52); CR **fail as printed** | C3 nd (59); CR pass | C3 pass; CR 0.04 **fail** | nc |
| A4 D3 cannot tell C5 from C0 (at most 0.65) | 0.70 **fail** | 0.54 pass | 0.99 **fail** | 0.54 / 0.52 pass |
| A4 D5 degraded list, C3 | 100 % pass | 99.8 % pass | 99.2 % pass | nc |
| A4 D8 degraded list, C0: after below before | +0.06 **fail** | +0.06 **fail** | +0.10 **fail** | nc |

D8's sign agreement, counted from the scorer's unit lines (it prints no verdict): classic 16 of 18 units, transcriptomics 15 of 16, DIA-limpa 1 of 3 (fewer than 5: description); 32 of 37 over the scripts.

**Predictions.** As predicted: P3 for C0 (100 %), P4, P4b for arms 7, 8, 31, 52, P5 (R6N12 100 %, 93.3 %, 100 %; S3 63 % and 69 %; C5 0 % outside DIA-limpa), P6 for classic and DIA-limpa and for BU's D2 (100 %), P7 (BN and BA in every run), P8 (0 exceedances of D5 and D6), A3 D1 (1.0607, 1.3416, 1.0000), A4 D5 in C3, the arm 65 description. Missed: P1 for D3 in DIA-limpa and transcriptomics and for S14 (D3 was computed in every classic and lipid/metab run); P3 for T025 (a pattern counted in 97 to 100 % of runs, not in fewer than 80 %); P4b for arm 51; P5 for DIA-limpa's C5 (15.7 %) and for D3 not seeing the tie in classic and transcriptomics; P6 for transcriptomics S8 with the batch removed (65 %, not about 10 %); A4's direction for D8. **P-R13 and every public-set prediction are not scored: the public stage has not run.**

**The misses, and what kind each is.**
- *Valid unfavourable results.* (1) D3's shuffle count is not a chance level in transcriptomics (the rule counts a pattern in 58 % of runs with nothing unwanted, 96 % at low counts) nor in DIA-limpa (18.6 %). (2) D7 for the batch-alone option is 0.060 and 0.054 from the moderated ratio; the rows show the variance moderation as the cause, not the approximate contrast step (classic S8: product 0.942, the arm's unmoderated ratio 0.941, moderated 0.860). (3) D8 in transcriptomics CR differs by two controls of fifty in the median run where one is allowed; the mean shares are equal (0.050 and 0.050). (4) A4 for D8: with a degraded list the share after is above the share before (0.25 against 0.18 in classic), because removing a factor that is not tied to the groups makes the changed controls easier to detect. (5) A4 for D3: the largest share is about 0.02 lower when the factor is tied to the groups at 0.3 (0.690 to 0.671 classic, 0.755 to 0.738 transcriptomics).
- *Not decided, and why.* The first-pass mark: at the shipped share 0.75 arm 31 fails in no run of H65 in any script. A3 D3's noise term and A3 D8 in C3: C3 has no factor, so there is a value only where the rule counts a pattern by mistake.
- *Instrument defects, reported and not corrected (A1-05: the coordinator's step).* (a) **Scorer:** `A3 D8` compares a median that is a multiple of 0.02 with the limit 0.02 in floating point. Classic CR and DIA-limpa CR have the same exact median, one control of fifty; the scorer prints fail for classic (0.020000000000000004) and pass for DIA-limpa (0.02). On exact arithmetic classic meets the limit, at the limit. (b) **Frozen pool:** in lipid/metab the decoy layout follows the injection order and is tied to the drift in every CR run (correlation 0.81 to 0.85; L1 script fact 3 recorded it before the freeze, S5.2 did not take it up), so CR is not a null cell for D2's set level and D4 there. C3 alone: 4.6 % / 4.6 %, 2.2 % / 3.4 %, 7.0 % / 5.0 %. (c) The scorer skips classic's cells of more than two groups in A3 D7 (the rows hold one comparison under the plain key); by hand they differ by 0.005 to 0.008. (d) The pooled A3 D7 hides single cells: lipid/metab arm 52 in BM differs by 0.26.

**Open for the coordinator and the owner:** whether (a) and (b) are ruled instrument corrections and the marks read again; the consequences of the decision table for D3's level in transcriptomics and DIA-limpa, for D8 in transcriptomics, for the arm 51 figure in the help, and for the two A4 sentences.

## The merge check (run 47595829698, `kit316-mergecheck-1`; VAL-665; predictions in `predictions-merge-check.md`): as predicted

Head f6a87460f (kit-316 with origin/v0.9-staging fb308d45f merged and the two expectations corrected for VAL-643 (3)) against base fb308d45f; 150 files on both sides in full; R CMD check on both sides. Staging was not merged again (two ledger rows ahead). Read from the results artifact only.

| class | files | result |
|---|---|---|
| M1, the two KIT-316 files | 2 | absent on the base; head `ok`, 417 and 700 expectations, none failing, none skipped |
| M2, edited by this ticket | 3 | `ok` on both sides; `test-kit261-norm-run-button.R` 105 against 135, the other two the same counts |
| M3, the eight that differ | 8 | failing on both sides; 7 `message-changed`, and `test-workflow-trx-declarations.R` `new-failure` (base 313 passed and 31 failed, head 318 and 32: the one test that passes on the base needs `trx_ruv_diagnostics` in its stored list, as in the earlier pass) |
| M4, the fourteen | 14 | the same on both sides, message for message |
| M5, every other file | 123 | the same on both sides: 118 `ok`; 5 failing: `test-workflow-saved-da.R` (753 and 198, as predicted), and four of the files the grep added, which are staging's: `test-module-ci-trx-da.R` (52 and 1), `test-module-ci-trx-design.R` (66 and 1 error), `test-omics-enrich-core.R` (222 and 20), `test-workflow-omics-owner.R` (78 and 1) |

- **M3 by step and field.** `test-omic-norm-module.R` (544 and 95 on both sides): 4 `html` digests (lipid, metab and the two of trx's UI) and the registered-output lists and their digests. `test-trx-norm-module.R` (88 and 21 against 86 and 23): the registered outputs and their rendered values gain the nine `ruv_diag_*` entries, every earlier value at its new position unchanged; the worker's operations and one notice list. `test-omic-da-module.R` (1177 and 192 against 1175 and 194): counts of store entries (7 steps), one operations list, one notice list. `test-omic-summary-module.R` (1669 and 34 against 1664 and 39): counts of store entries (10), calls (1), notices (1). `test-workflow-operation-registry.R` (2 failing on both; 1107 against 1135 passing), `test-workflow-omics-declarations.R` (25 against 27), `test-workflow-omics-binding-steps.R` (2 against 3): the `*_ruv_diagnostics` names in the stored lists. No state, table, existing figure, statistic or output hash differs between the sides in a head-only message. **Limit, as before:** a UI or outputs digest is one hash of the whole.
- **M6:** no finding. No file fails on the head alone outside M3; no failure in M1 or M2.
- **R CMD check:** 0 errors, 3 warnings, 3 notes on both sides; the six findings identical; none only on the head; build and install succeed on both.
- **Cost:** 94.59 core-h (head tests 46.24, base tests 46.16, checks 2.09, plan and results 0.10) against about 100 projected; allowance 110 (VAL-665), on neither the engineering nor the simulator line.

## The wording changes of VAL-666 and VAL-668 (run 47613823689, `kit316-wording-1`; predictions Addendum W): as predicted

- **Change (9672966c9).** `diag_d8_removal` reads "If some of these <features> change with your groups, the share after the removal can be higher than before." `diag_d3_count_caution` is new: "In simulated data with no hidden pattern, this count found a pattern in %s %% of runs instead of about 5 %%, so read it as an upper bound.", shown directly after D3's count sentence where the route's label has an entry in `RUV_DIAGNOSTICS_D3_NULL_RATE` (`counts_model` 41, transcriptomics; `unweighted` 12, DIA with limpa; `R/func_ruv_diagnostics.R`, its comment cites VAL-668). Classic proteomics, lipidomics and metabolomics have no route label and never show it; the batch variant of D3 does not show it (its rate was not measured: for the coordinator if it should). Both strings are in `omicGuiRuvTexts` only and hold none of T9's words; the final wording is the owner's.
- **Fail-first.** Base d917d70ce (the merge-checked package code with the new test): the new test stops with one error, the constant does not exist; the 700 earlier expectations pass. Head 9672966c9: 736 expectations, none failing.
- **Other files.** `test-kit316-ruv-diagnostics.R` 417 `ok` on both sides. `test-omic-norm-module.R` the same on both sides (544 passed, 95 failed): no UI `html` digest and no other digest moved. `test-trx-norm-module.R` 86 passed and 23 failed on both sides; the messages change in three steps (in process: the automatic run, the manual run; managed: the automatic run), in two rendered outputs and no other: the `<ui>` digest of `ruv_diag_assay1` (71539b03... to 0757e128...) and the alternative text of `ruv_diag_d3_assay1`, which gains the caution with 41.
- **For VAL-410 (nothing edited):** those two rendered outputs of `test-trx-norm-module.R`, which the re-record takes at the merged head as part of the eight files. Not exercised by a module journey, so not observed in a stored reference: the caution on DIA with limpa, and the new D8 sentence (no journey of these files reaches D8 `ok`).
- **Cost:** 2.58 core-h (ceiling 6). Integration allowance (VAL-665): 94.59 + 2.58 = 97.17 of 110.
- **Not run again after this change:** the 150-file pass and R CMD check, which ran on f6a87460f. Since then the package differs by these three files only (22 lines) and the test file.

## Not verified on this base (stated so that no reader takes them as tested)

- The limpa half of the proteomics action (`diaRuvDiagnosticsRunInputs` on a state `ruv_covariates`) **is tested since the correction pass** (audit Addendum 1, A1-07): the I-01 route test runs the limpa step on a store with a supplied list and asks D8 through the action; it fails on the base and passes on the head (run 47534919712).
- The transcriptomics after stage is tested for the declared design `groups_all_features` with a user's k (before stage, D7, the saved estimate). The supplied-controls kernel of D8 on transcriptomics (`trxRuvFactors` on the counts without the held-out genes) **is tested since the correction pass** (the I-02 transcriptomics route test: D8 `ok` through the run's own kernel; A1-07). The legacy grid's run is executed by no test of this file; the legacy grid's after stage ran inside the existing module journeys (its D3 and D7 sentences are in their captured outputs); no test compares its numbers, and they were reproduced once outside R (`d7-noise-reproduction.py`: the same pattern shares, 0.65, 1.00, 1.04 and 1.03).
- The requests' observers in the running application (tab entry, end of a run, proteomics' state observer, "Compute") are covered by `requestOmicNormRuvDiagnostics`' unit test and by the existing module journeys, which now show the after-stage requests of transcriptomics in process and managed, and the proteomics tab-entry requests managed (the lists that moved). **Since the correction pass a test drives "Compute" in the application** (`test-kit261-norm-run-button.R`: entry gives the size status, "Compute" disables Run and a press is refused, a failure at the worker is logged, a second "Compute" computes; A1-07). The proteomics state observer is still covered only as said above.
- T9's decision guard covers the run settings of lipidomics and metabolomics and the arguments of the option table's marks, the availability key, the chosen design and the transcriptomics request. The proteomics run settings are not in it: they are built inside the proteomics normalisation module from its inputs and the head, and nothing this ticket adds is among those inputs.
- T11's whole-journey replay through `replayWorkflowAnalysisRecord`, and T13 on a real worker process (deviation 7).

## Decided by the coordinator, 2026-12-05 (no question is open)

1. **D2's share.** The sentence prints the share on the features measured in every sample beside its level (consistent with K-40, where A1 for D7's overlap is judged on those features), and the share over all readable features as a separate number without a level. This is what the code and the draft texts already do (`diag_d2_share` with `share_above_complete` and the level's sentence; `diag_d2_share_all`); nothing changed.
2. **P-R13's denominator.** The share and "lead by the share" use `pair_missing` (a missing value among the samples of the contrast's two groups), as VAL-563 reads ("among features with a missing value" in that contrast's pair); the reading's count stays as written (any sample). D7 records both. Frozen in `predictions.md` (P-R13 note) before any public request.
3. **The second dependents pass** on the merged head is approved inside the raised ceiling (see the budget above).
4. **The two files green on the base and red on the head** are edited on the merged head (deviation 9).
5. **The D7 noise term of 1.00** is explained above (a property of the legacy grid's factors).
6. **The two owner items** (transcriptomics has no legacy status in D7; the two further "Applying transcriptomics step ..." notices) are in the owner's list below and are not changed.

### Decided by the coordinator after the simulator stop point, 2026-12-05

7. **Ceilings.** Simulators 355 to 405 core-h, ticket total 495 to 580; no cut step; four-hour jobs; no reuse of D3's saved estimate in arm 61's decoy request (unverified, and it changes the run copies).
8. **BP50 layouts with one batch level.** The guard is KIT-314's to correct (a classed "not applicable" outcome, not an error); it went to that implementer. The counting rule, to be written into the section-5 freeze: such a run is counted and reported as "not applicable" with the number of such runs, and no seed is redrawn. In the projection it is a counted run at the measured BP50 cost (expected 300 x 2 / 924 = 0.65 runs per script that runs BP50: classic and transcriptomics).
9. **The automatic shuffle part timing out at exactly the size limit** (20,000 by 100) is a product engineering item outside this ticket. Nothing is changed here.
10. **Three script facts, read as recorded and confirmed at the freeze** (`predictions.md`, L1 addendum B): in lipid/metab a T-cell's strength is the total of the unwanted part; CR in limpa is the centre's generator under its own seed index; lipid/metab defines no BP25, BP50, BU, BC or BM.
11. **VAL-587** (staging afcf64a4) extends the transport fallback of VAL-557 to this ticket's public lifecycle and public stage; KIT-317's fetch-once cache does not apply to this ticket's public stage.
12. **The blind deviation** (one k of a non-counted run on the lipid/metab console) is accepted; the print is silenced for the merged-head requests. Done in `sim/k316_s4.R` (edit 8: under `K316_REDACT` the table is not printed; the check runs as before) and in `sim/k316_lifecycle.R` (the unpatched script's console is written to `base.console`, which no request uploads). The meta file never held the k and is unchanged. Checked locally by the splice emulation and bracket balance only; the runner's parse check and the lipid/metab lifecycle on the merged head are their first execution.
13. **Order from here.** Parked until KIT-313 and KIT-314 Part B are on v0.9-staging; then the merge, the lifecycle again on the merged head, the Fable implementation audit, and only then the counted requests.

14. **For the merged-head step (coordinator's note, 2026-12-05; KIT-314 audit N-08; done for origin/kit-314 001e3a5e ahead of the landing, see the section "origin/kit-314 merged ahead of its landing"; to be done again at the landing).** `sim/k316_common.R` pins KIT-314's run copies at 85f528d1, and four of them have changed since (the one-level fix, the VAL-590 change of arm 7, the package-route lipid/metab copy); `k314_s4.R` is not pinned at all. At the merge: re-pin every KIT-314 run copy, `k314_s4.R` included, to the commit that landed on v0.9-staging, record the sha256 of each, re-check every anchor (the lipid/metab run copy lists its own plumbing today and may have to be rebuilt on `k314_s4.R`), and update L1 addendum B 1(c) in `predictions.md` (whether lipid/metab now defines declared-batch cells). The lifecycle on the merged head is the first run of the re-pinned copies.
15. **Request rule (KIT-129 121e526d3).** Every run-tests request that touches transcriptomics tests sets `env: {"MULTISCHOLAR_TRX_MANIFEST_NOTE": "1"}`; without it the 23 transcriptomics test files stop on the corpus digest (this is what failed one file of run 47431910208).

## Simulator-script facts that differ from the ticket's text (for the coordinator's correction of the ticket; scripts as read on origin/kit-313, base 35e5a25a; nothing was changed for them)

| # | Ticket line and text | True fact in the scripts |
|---|---|---|
| 1 | `KIT-316.md:217` "CR 46 (the centre with the factor scores drawn without the orthogonalisation ...)" and `:25`, `:227`, `:237` (cells whose tie is fixed at exactly 0 leave A1; limpa runs C0, C3, CR) | The limpa script never orthogonalises its factor: the tie to the groups is random in every limpa cell. There CR is C0's generator, and the list of cells "fixed at exactly 0" does not apply to limpa |
| 2 | `KIT-316.md:264` P6 "... in S8 and in BU alike (the centre's factor remains in both)" | The centre's factor remains in S8 in classic and limpa only. In transcriptomics the batch replaces the factor in S8; in lipid/metab S8 is drift plus a step with no factor. P6's reason holds for classic and limpa |
| 3 | `KIT-316.md:258` A4 "D5 with the degraded list (10 changed among 50) in C3" (and derivation (ii) at `:263`) | Lipid/metab has no oracle 50 and no degraded 40 + 10 list: 5 internal standards per assay, and its arm 9 is contaminated standards. A4 with the degraded list cannot run there |
| 4 | `KIT-316.md:217` "T025 43, T05 44, T1 45 (the centre with factor strength 0.25, 0.5, 1)" and `:230` | Strength is a cell parameter in classic and limpa only. In transcriptomics it is the global `RATIOS`, in lipid/metab the global `STRENGTH`, which the drift shares. The three cells need a per-cell strength field in those two run copies |
| 5 | `KIT-316.md:217` "seed indexes beyond KIT-314's 30 to 42, the same in every script" (and `:28` "new cell indexes 43 to 47") | The limpa script's seed index is shifted by 3 against the others (S1 to S14 are 11 to 24 there, 8 to 21 elsewhere). "The same in every script" needs a stated rule for limpa |
| 6 | `KIT-316.md:227` (CR in the null pools at 500 runs) and `:321` | Classic and limpa class a cell as "core" by its name, and the class decides the run count; a cell named CR is classed core there. The run count of CR has to be set explicitly in those run copies |

## Draft strings for the owner (VAL-560 F)

Every entry of `omicGuiRuvTexts` whose name starts with `diag_` (104 entries, `R/utils_omic_gui_config.R`; 97 before the batch options' diagnostics, whose seven are marked "batch options" below) is a draft for the owner: the headings, the captions of the two stages, the rule L sentences, one or more sentences per diagnostic and status, the plot axis titles and the D1 table heading. The table with one row per entry is written when the routes are in (their statuses add no further text).

### The list, as written in `omicGuiRuvTexts` (`R/utils_omic_gui_config.R`, at commit time lines 1687 to 1804)

Each entry is one template; `%s` is a number or a name filled in by `ruvDiagnosticSentences`, `%%` a per cent sign; `feature` and `features` are the omic's words (protein, gene, lipid, metabolite). Two further drafts are outside this table: the NEWS sentence of this ticket (`NEWS.md`, first entry under the unreleased heading) and the tab's log line "RUV diagnostics not computed: <reason>".

Two items for the owner beside the texts (coordinator, 2026-12-05: listed here, not changed now):
- **Transcriptomics has no "legacy option" status in D7.** The transcriptomics test puts the factors in the count model under every option, the automatic grid included, so `diag_legacy` ("it tests the corrected values ...") is never shown there; D7 is shown with `diag_d7_counts_model` ("Computed on log-CPM by least squares; the test itself uses a count model, for which this number was not checked.").
- **Two further notices under a managed session.** The two diagnostics requests after a run are queued actions of the managed runner, which shows its ordinary notice for each: "Applying transcriptomics step ..." appears twice more, after "Normalization complete! Proceeding to DE analysis." (the same notice text per omic on the other routes). The text is the runner's, not this ticket's.

```r
diag_heading = "What your data show",
diag_head = "These plots describe your data. They do not choose for you. No approach is best on every data set.",
diag_caption_before = paste("Before normalisation, on log2 values with each sample's median removed; some of what",
    "stands out here may be removed by your normalisation."),
diag_caption_before_counts = paste("Before normalisation, on TMM log-CPM; some of what stands out here may be removed",
    "by your normalisation."),
diag_caption_after = "After your normalisation.",
# batch options: the caption after a run of one of KIT-314's batch designs (ticket section 9)
diag_caption_after_batch = "After your normalisation, before the batch is removed for plots.",
diag_assay = "Assay %s",
diag_d1_heading = "Groups and batches",
diag_d2_heading = "Variation the declared batch explains",
diag_d3_heading = "Patterns left after the groups",
diag_d3_batch_heading = "Patterns left after the groups and the batch",
diag_d4_heading = "What the patterns go with",
diag_d5_heading = "Your control features between the groups",
diag_d6_heading = "The estimated factors",
diag_d7_heading = "Effect on your comparisons",
diag_d8_heading = "Controls not used for the estimate, before and after",
# Rule L. %s: the labels rearranged, where, the level, the arrangements.
diag_level = "With the %s labels rearranged %s this was at most %s in 95 of 100 arrangements (%s).",
diag_level_within = "within your groups",
diag_level_among = "among your samples",
diag_level_enumerated = "all %s arrangements",
diag_level_drawn = "%s arrangements drawn at random, seed %s",
diag_level_too_few = "Too few samples for a chance level (%s distinct arrangements).",
diag_level_technical = "Chance level not available yet with technical replicates.",
diag_d1 = "Your %s groups and %s batches: the table gives the number of samples of each group in each batch.",
# batch options: shown only while the batch options are offered (test features on); one sentence per comparison
diag_d1_cost = paste("With the batch in the statistical model, the comparison %s has standard errors %s times as",
    "large from the layout alone, and %s fewer degrees of freedom (%s to %s)."),
diag_d1_separable = "These comparisons can be separated from the batch: %s.",
diag_d1_inseparable = paste("%s cannot be separated from the batch: a difference between these groups could be a batch",
    "difference. The options that use the batch cannot separate them. Removal without the batch sometimes did so on",
    "one public data set and cannot be relied on."),
diag_d2 = sprintf(paste("The batch explains %%s %%%% of the variation left after the groups in a typical %s (median of %%s",
    "measured in every sample)."), feature),
diag_d2_share = sprintf(paste("%%s %%%% of these %s are above the level one %s reaches 5 times in 100 when the batch has",
    "no effect."), features, feature),
diag_d2_share_all = sprintf("Of all %%s %s with enough samples, %%s %%%% are above that level.", features),
diag_d2_nested = "Only differences between batches of the same group can be measured here.",
diag_d2_one_level = "Not computable: the batch has one level.",
diag_d2_same_as_groups = "Not computable: the batch is the same as the groups.",
diag_d2_too_few_df = "Not computable: too few samples to measure the batch beside the groups.",
diag_d2_no_feature = sprintf("Not computable: no %s has enough samples.", feature),
diag_d3_count = "After your groups are removed, the run's rule counts %s patterns.",
diag_d3_count_one = "After your groups are removed, the run's rule counts 1 pattern.",
diag_d3_count_units = "After your biological samples are removed, the run's rule counts %s patterns.",
diag_d3_count_units_one = "After your biological samples are removed, the run's rule counts 1 pattern.",
diag_d3_count_batch = "After your groups and the batch are removed, the run's rule counts %s patterns.",
diag_d3_count_batch_one = "After your groups and the batch are removed, the run's rule counts 1 pattern.",
# VAL-668 (owner, 2026-12-06): after D3's count, transcriptomics (41) and DIA with limpa (12) only
diag_d3_count_caution = paste("In simulated data with no hidden pattern, this count found a pattern in %s %% of runs",
    "instead of about 5 %%, so read it as an upper bound."),
diag_d3_pattern = paste("Pattern %s holds %s %% of the remaining variation (shuffled data: %s %% on average); in %s of",
    "%s shuffles the pattern in this place was at least this large."),
diag_d3_rule = "A pattern is counted when at most %s of %s shuffles reach it and every pattern before it was counted.",
diag_d3_noise = sprintf(paste("If the counted patterns joined the statistical model, as the approach that uses all %s as",
    "controls adds them, the noise of a typical %s would change by a factor of %%s (the same number of patterns in",
    "shuffled data: %%s)."), features, feature),
diag_d3_overlap = "For %s the overlap with the comparison would be %s.",
diag_d3_approximate = paste("These two numbers are approximate here: the run estimates its factors after your",
    "normalisation."),
diag_d3_approximate_counts = paste("These two numbers are approximate here: the run estimates its factors on another",
    "scale of the counts."),
diag_d3_basis = sprintf("%%s %s measured in every sample; seed %%s.", features),
diag_d3_limit = paste("This shows how much variation there is beyond your groups. It does not show its cause, or",
    "whether removing it lowers false discoveries. Patterns taken from the data lower the noise number even in",
    "shuffled data."),
diag_not_computable = "Not computable: %s",
diag_d3_batch_nothing = "Not computable: the batch is the same as the groups, so nothing further is removed.",
diag_not_computed_size = sprintf(paste("Not computed automatically for a data set of this size (%%s %s measured in every",
    "sample, %%s samples)."), features),
diag_compute = "Compute",
diag_timed_out = "Not computed: it took longer than %s s.",
diag_d4 = "The %s accounts for %s, after the groups.",
diag_d4_item = "%s %% of pattern %s",
diag_d4_missing = "The %s has missing entries: not computable.",
diag_d4_constant = "The %s is the same for every sample of a group: not computable.",
diag_d4_colour = "Colour the samples by",
diag_d5 = sprintf(paste("%%s of your %%s control %s (%%s %%%%) differ between the groups at p < 0.05; one control does so 5",
    "times in 100 by chance."), features),
diag_d5_shift = "The largest shift is between %s and %s: the controls are %s log2 lower in %s (median).",
diag_d5_either = sprintf(paste("Either something unwanted differs between your groups, or some of these %s do change",
    "with your groups; the data cannot tell these apart."), features),
diag_d5_normalisation = sprintf(paste("A shift of all controls in one direction can also come from the normalisation",
    "when many %s change in the same direction."), features),
diag_d5_unreached = paste("Controls that the unwanted variation does not reach (for example standards added late)",
    "show nothing here."),
diag_d5_none_in_data = sprintf("None of the %%s control %s of your list is in the data.", features),
diag_d5_none_usable = sprintf("None of your %%s control %s was measured in enough samples of every group.", features),
diag_d6 = "Factor %s against your groups: %s (a factor unrelated to your groups: at most %s in 95 of 100).",
diag_d6_batch = "Factor %s against your batch: %s (a factor unrelated to your batch: at most %s in 95 of 100).",
diag_d6_joint = "All %s factors together: %s (unrelated factors: at most %s).",
diag_d7 = sprintf(paste("%%s: with the factors in the statistical model the standard error of a typical %s's fold change,",
    "before the test's variance moderation, changes by a factor of %%s: noise %%s, overlap with this comparison %%s",
    "(each the median of %%s %s; the three need not multiply exactly)."), feature, features),
# batch options: D7's first sentence after `batch_in_model`, and after `groups_all_features_batch`
diag_d7_batch = sprintf(paste("%%s: with the batch in the statistical model the standard error of a typical %s's fold change,",
    "before the test's variance moderation, changes by a factor of %%s: noise %%s, overlap with this comparison %%s",
    "(each the median of %%s %s; the three need not multiply exactly)."), feature, features),
diag_d7_factors_batch = sprintf(paste("%%s: with the factors and the batch in the statistical model the standard error of a",
    "typical %s's fold change, before the test's variance moderation, changes by a factor of %%s: noise %%s, overlap",
    "with this comparison %%s (each the median of %%s %s; the three need not multiply exactly)."), feature, features),
# batch options: the reference of a batch term, exact from the layout (D1's number)
diag_d7_layout = "From the layout alone, with every sample measured, the batch gives an overlap of %s.",
# batch options: in place of diag_d7_noise
diag_d7_noise_batch = sprintf("A batch that does not affect a %s leaves the noise number at about 1.00.", feature),
diag_d7_noise_factors_batch = sprintf("Factors and a batch that do not affect a %s leave the noise number at about 1.00.",
    feature),
diag_d7_counts = sprintf(paste("For %%s %s the overlap on the samples where the %s was measured is above 2, for %%s above",
    "5, for %%s above 10; %%s can no longer be compared."), features, feature),
diag_d7_moved = "%s fold changes differ by more than %s log2 between the two models.",
diag_d7_reference = "Random factors of the same number give an overlap of at most %s in 95 of 100.",
diag_d7_noise = "Unrelated factors leave the noise number at about 1.00.",
diag_d7_noise_shuffled = "Patterns taken from the data lower it even in shuffled data (%s here).",
diag_d7_limit = "A factor below 1 does not show that false discoveries fall.",
diag_d7_unweighted = "Computed without the measurement precision weights.",
diag_d7_counts_model = paste("Computed on log-CPM by least squares; the test itself uses a count model, for which this",
    "number was not checked."),
diag_d7_technical = "Not available yet with technical replicates.",
diag_d7_not_computable = "Not computable: the terms of this approach add nothing to your groups.",
diag_legacy = paste("Not shown for this approach: it tests the corrected values, whose uncertainty does not include the",
    "removal (see the simulation figures above)."),
diag_d8 = paste("Controls not used to estimate the factors: %s of %s (%s %%) differed between the groups before the",
    "removal, %s of %s (%s %%) after; about 5 %% are expected after a removal that leaves no group difference in them."),
# VAL-666 (owner, 2026-12-06); until then: "... the removal can take that difference out as well."
diag_d8_removal = sprintf("If some of these %s change with your groups, the share after the removal can be higher than before.",
    features),
diag_d8_size = paste("Not shown: this check is validated only with at least %s controls measured in every sample and",
    "at most %s factors (here: %s controls, %s factors)."),
diag_d8_refused = "Not computable: %s",
diag_axis_share = "Share of the variation left after the groups that the batch explains",
diag_axis_features = sprintf("Number of %s", features),
diag_axis_expected = "Expected when the batch has no effect (one feature's chance law)",
diag_axis_p = "p-value of the difference between the groups",
diag_axis_controls = "Number of controls",
diag_axis_flat = "Expected when no control differs",
diag_axis_pattern = "Pattern %s (groups removed)",
diag_axis_group = "Group",
diag_axis_factor = "Factor %s",
diag_axis_factor_value = "Value of the factor in each sample",
diag_axis_product = "Standard error with the factors relative to without (1 = no change)",
diag_axis_before = "Before the removal",
diag_axis_after = "After the removal",
diag_table_group = "Group")
```
