# KIT-316 inventory (ticket section 3.8), read on 91d97960 (kit-314 Part A head; kit-312 without its correction pass)

Ticket `tickets/kit/KIT-316.md` r1.2, sha256 `7a2372f746724adf30aedc7544a30103168be00ebd47a6aa50c0b9c77df5dc02`; plan audit with Addendum 1 sha256 `58a5589b...a4be`. No code was changed for this table.

What the base does not hold (coordinator, 2026-12-04: no merge until each lands on staging):

| Missing | Head | What it blocks here |
|---|---|---|
| KIT-313 | origin/kit-313 ca9de343d (12 commits) | D6 (`ruvFactorDesignCorrelation`, `ruvDesignCorrelationReference`, `R/func_ruv_first_pass.R`); arm 64; the simulator run copies section 5 builds on |
| KIT-315 | origin/kit-315 223625d13 (3 commits) | T12 and the lipid/metab half of T9 (the section is shown for proteomics and transcriptomics only: `OMIC_RUV_DESIGN_DEFAULT_OMICS`, `R/utils_omic_gui_config.R:1353`) |
| KIT-312 correction pass | origin/kit-312 628796371 (2 commits) | "a held list pre-selects `supplied_controls`" in T9's fixtures |
| KIT-314 Part B and C | not on any branch | `batch_in_model`, `groups_all_features_batch`, arms 51, 52, 17, the declaration cells and their seed table; ticket 5.1 lets `predictions.md` be frozen only after those tables are committed, so no simulator request (lifecycle, pilot) can be sent |

## (a) Head state at tab entry and the matrix the RUV step reads

| Route | Entry trigger, action | Matrix and design out of the state | Scale at entry | Matrix the RUV step reads |
|---|---|---|---|---|
| Lipid, metab | `runOmicNormTabEntry` `R/mod_omic_norm.R:199` -> `runOmicNormPreQc` `:218`; managed `omicsManagedProduct("<prefix>_qc_figures", ...)` `:231`, handler `computeWorkflowOmicsQcFiguresAction` `R/utils_workflow_omics_declarations.R:2962`; in process `binding$qc_plots` `:249` | `readWorkflowExecutionComponents(manager, source, fields = binding$fields)`; slots `omicsRuvAssaySlots` `R/func_omics_ruv_factors.R:66`; per assay `omicsRuvAssayValues(assay, id_column, design_samples, assay_name)` `:74`; design `object@design_matrix`, `@sample_id`, `@group_id`, `@technical_replicate_id`, literal `batch` | raw intensities; log2 is a run step (`omicsLog2SampleColumns`, `R/func_metab_s4_transformation_methods.R:23`); offset `config$norm$panels$log2$offset %||% 0` (`R/mod_omic_norm.R:518`), a recorded one by `omicNormRecordedLog2Offset` `:314` | the normalised state per assay through `omicsRuvAssayValues` in `runOmicsRuvFactors` `R/func_omics_ruv_factors.R:240, :286` |
| Proteomics classic (DIA, LFQ, TMT) | `runProtNormTabEntryWorkflow` `R/mod_prot_norm_workflow_helpers.R:608`; managed `protNormFiguresDispatcher` `:402` (operation `normalization-qc-figures`, handler `computeWorkflowDiaQcFiguresAction` `R/utils_workflow_dia_products.R:2275`) | `readWorkflowExecutionComponents(manager, ref)`; `as.matrix(object@protein_quant_table[, samples])`, ids `object@protein_id_column`; design slots as above | log2 already | `normalized` (`R/utils_workflow_dia_products.R:393`), saved as a checkpoint; the count reads `normalized@protein_quant_table` (`R/func_prot_norm_optimization_helpers.R:1376`) |
| DIA with limpa | same tab entry; RUV is the separate step `protein_ruv_covariates` | the same object; protein estimates are complete log2; DA values `object@args$limpa_dpc_quant_results$quantified_elist$E` | log2 | the step's source state: `computeDiaRuvCovariatesByRule` `R/utils_workflow_dia_products.R:1600`, count `:1664` |
| Transcriptomics | **none at entry**: `pre_qc_on_entry = FALSE` (`R/utils_omic_gui_config.R:3168`); `computeWorkflowTrxQcFiguresAction` `R/utils_workflow_trx_declarations.R:925` runs only inside the run | `trxAssayInputs(readWorkflowOmicsState(...))` `R/func_trx_s4_class.R:32`: `$counts`, `$design` (`Run`, `group`, other columns kept), `$group` | counts; TMM log-CPM by `trxTmmLogCpm(counts, group)$log_cpm_tmm` `R/func_trx_normalisation.R:11` | count of factors: the saved TMM log-CPM product (`:361`, `estimateRuvFactorCount` `:493`); factors: `trxRuvFactors` on upper-quartile counts, `R/func_trx_ruv.R:336` |

## (b) What a run saves, and whether an `after` action can read it without touching the step

Yes on every route: a read-only action given the post-RUV state reference reads factors, saved estimate, k, controls, the values the test uses and the matrix that entered the RUV step from saved states and products. No RUV or DA compute function needs a new argument, so no scope decision is needed.

| Route | Product | Factors | Saved estimate | Values the DA tests | Matrix that entered RUV |
|---|---|---|---|---|---|
| Lipid, metab | `<prefix>_ruv_science` (`R/utils_workflow_omics_declarations.R:2948`) | `value$factors[[assay]]$W` | `value$k_estimate[[assay]]` (`:1440`) | `object@args$ruv_uncorrected_assays` (`:1425`), supplied controls removed | the step's source state |
| Proteomics classic | `normalization_science` (`R/utils_workflow_dia_products.R:1147`) | `W1..Wk` in the final state's design (`attachProtRuvModelFactors`) | `value$ruv_result$k_estimate` (`:467`, `:493`) | `object@args$ruv_uncorrected_quant` | `value$normalized`, a saved checkpoint reference |
| DIA with limpa | `ruv_covariates_science` | `value$W` (`:1778`) | `value$ruv_result$k_estimate` (`:1770`) | `args$limpa_dpc_quant_results$quantified_elist$E` | the step's source state |
| Transcriptomics | `trx_ruvs_science` (`trxStateRuvs`, `R/utils_workflow_trx_declarations.R:132`) | `value$W` | the grid product's `k_estimate` (`:373-378`, `:510`) | state counts; for least squares the saved TMM log-CPM | the same log-CPM product |

Refit functions passed to `ruvExactContrastsFit` (`R/func_general_ruv_factor_count.R`): lipid/metab `omicsRuvExactContrastsFitFn` (`R/func_omics_ruv_factors.R:616`, `limma::lmFit`, block and correlation under technical replicates); proteomics classic `runProtRuvModelContrasts` (`R/func_prot_da_model_stats.R:519-523`); limpa `limpa::dpcDE` (`R/func_prot_da_model_methods.R:391-392`); transcriptomics none (edgeR). D7's two plain fits use `limma::lmFit` on the values the test uses.

## (c) The control list before the run

Bus field `workflowData$ruv_control_list` (character vector or NULL), set at design save (`R/utils_workflow_omics_design.R:105`, proteomics `R/mod_prot_design_builder_helpers.R:48`), restored with a session (`R/utils_workflow_dia_sessions.R:1367`), read by the tab at `R/mod_omic_norm_panels.R:565`. Helpers: `trxCanonicalControlIds` (`R/func_trx_ruv.R:227`), `trxControlListSha256` (`:232`). The list is **not** in the head state unless the QC filters ran protected, so the `before` action receives it as a parameter (free-form parameters, limit 65,536 bytes) and the product keeps only its sha256 and counts.

## (d) Record carrier

`buildWorkflowAnalysisRecord` (`R/utils_workflow_analysis_record.R:452-674`) builds one flat list from the head snapshot. A top-level element `ruv_diagnostics`, fed from a head field of its own (not `snapshot$exports`, whose every entry is re-run by replay as an analysis, and not `record$analyses`), is read by none of the three readers that require every RUV field (`protIntegrationInputCorrection` `R/utils_workflow_dia_summary.R:247`, `trxIntegrationInputCorrection` `R/utils_workflow_trx_declarations.R:1180`, `omicsIntegrationInputCorrection` `R/utils_workflow_omics_declarations.R:3334`) and is outside `RUV_DESIGN_RECORD_FIELDS` and `RUV_DESIGN_REQUEST_PARAMETERS`. `validateWorkflowAnalysisRecord` (`:687`) accepts an unknown top-level element. Printing follows the idiom `if (!is.null(x)) out$sheet <- x` (`workflowAnalysisRecordTables` `:1360-1408`), so a record without the section prints as before. Replay: one block after the step loop of `replayWorkflowAnalysisRecord` (`:957-1241`, before `:1219`) regenerates both stages from the replayed states.

## (e) Sequences, triggers, deadlines, request lists

| Route | Before: where the entry figures are queued | After: where the RUV step is delivered |
|---|---|---|
| Lipid, metab | `runOmicNormPreQc` `R/mod_omic_norm.R:219` (managed `:233-235`, in process `:249`) | managed `runWorkflowOmicsManagedNormalisation` `R/utils_workflow_omics_actions.R:401` (deliver `:459-473`); in process `runWorkflowOmicsInProcessNormalisation` `:574` |
| Proteomics classic | `runProtNormTabEntryWorkflow` `R/mod_prot_norm_workflow_helpers.R:607` (managed `:667-678`, in process `:680`) | `dispatchProtNormNormalization` `:873`; in process `runProtNormNormalizationWorkflow` `:717` |
| DIA with limpa | `dispatchProtNormPassThrough` `:434` | `dispatchProtNormRuvCovariates` `:517` |
| Transcriptomics | no entry action exists; a `before` trigger is new code on this route | `runTrxNormManaged` `R/utils_workflow_trx_norm.R:83`; `runTrxNormInProcess` `:115` |

Registration of a commit-nothing action: `omicsRoutePublications` (`R/utils_workflow_omics_declarations.R:2214`), `trxRoutePublications` (`R/utils_workflow_trx_declarations.R:1238`), both registered by the loop at `R/utils_workflow_operations.R:943-953`; proteomics by its own `registerWorkflowOperation` call (`:917`). Handler shape `function(manager, request, variant)` returning `list(checkpoint, reference, display)`.

Deadlines: `workflowExecutionPolicy()` `R/utils_workflow_execution.R:668-678` (1,800 s); per operation `worker_deadline`, validated 60 to 14,400 s (`R/utils_workflow_operations.R:397-400`), no entry sets one today. Consequences: (1) the deadline belongs to an operation name, so "300 s automatic, 1,800 s on request" needs two operation names or an in-compute limit; (2) a forced 1 s timeout is below the validator's floor; (3) in process there is no worker deadline. Engineering decision: the automatic limit is enforced inside the compute (`ruvDiagWithDeadline`, option `MultiScholaR.ruv_diagnostics_deadline`, default 300 s), the same on both routes; the worker's policy deadline stays as the outer bound.

Tests that assert request lists or counts (they see two more requests per stage where the section is shown): `test-kit266-limpa-combined-qc-figure.R`, `test-trx-norm-module.R`, `test-kit261-norm-run-button.R`, `test-workflow-omics-worker.R`, `test-workflow-operation-registry.R`, `test-workflow-trx-declarations.R`, `test-workflow-omics-declarations.R`, `test-workflow-omics-binding-steps.R`, `test-prot-norm-worker-figures.R`, `test-prot-norm-core.R`. UI digests: `test-omic-norm-module.R:89-191, :1819`. Lanes that set `MultiScholaR.ruv_design_panel = FALSE` never show the section.

## (f) Simulator scripts (kit-313 run copies on origin/kit-313; base 35e5a25a)

| Fact | classic | limpa | transcriptomics | lipid/metab |
|---|---|---|---|---|
| Cells of 5.3 defined | all 17 | all 17 | all 17 | all 17 |
| Seed index | position minus 1 (C0-C7 0-7, S1-S14 8-21, H65 22, G4 23, G6 24) | **shifted by 3** (S1-S14 11-24, H65 25, G4 26, G6 27) | explicit, as classic | position minus 1, as classic |
| Oracle 50 and degraded 40 + 10 | drawn with the data | drawn after quantification, independent streams | drawn inside arms 8 and 9 | **no**: 5 internal standards per assay; arm 9 is contaminated standards |
| Arms 1, 2, 7, 8, 17, 31 | yes | yes | yes (arm 7 calls `RUVSeq::RUVs` directly) | yes |
| Strength | cell parameter (3) | cell parameter (3) | **global** `RATIOS` | **global** `STRENGTH`, shared with the drift |
| How rho is fixed | scores residualised on the basis (group, batch step, earlier factors): exact | **not orthogonalised**: the tie is random in every cell | `qr.resid` on the group model: exact | `lm` residuals on the group: exact for the factor, not for the drift |
| S8 | batch step in the basis; the centre's factor kept, orthogonal to group and batch | centre's factor kept, random relation | **the batch replaces the factor** | drift plus step, **no factor** |
| k in the script | `sva::num.sv`, B = 20 | same | same, on TMM log-CPM | same, per assay |
| Size | 1,000 by 12, 25 % missing | 4,000 precursors to 1,000 proteins, complete | 5,000 genes, none missing | 2 assays of 150 features and 5 standards, 25 % missing |

Seed rule `100000 + 10000 x index + run`; stream of an arm `seed x 100 + arm`. KIT-313's ranges: setting 1-1,000, acceptance 1,001-1,500; C1, C7, G4, G6 setting 1..S, acceptance S+1..S+A (S at least 1,500, A at least 500, sized by its pilot); held-out 1-500; pilot 9,001-9,020. KIT-314 has committed no cell or seed table.

Facts that differ from the ticket's text (reported to the coordinator; nothing was changed for them):
1. Limpa does not orthogonalise the factor, so CR is C0's generator there and the "tie fixed at exactly 0" list of 5.4 does not apply to limpa.
2. In transcriptomics and lipid/metab S8 has no centre factor, so P6's reason ("the centre's factor remains") holds for classic and limpa only.
3. Lipid/metab has no degraded 40 + 10 list, so A4 with the degraded list cannot run there.
4. Strength is not a cell parameter in transcriptomics or lipid/metab; T025, T05 and T1 need a per-cell strength field there, and in lipid/metab the drift shares the strength.
5. Limpa's seed index is shifted by 3, so "indexes 43 to 47, the same in every script" needs a stated rule.
6. CR is classed "core" by name in classic and limpa (the class decides the run count).

## (g) `omicBatchDeclaration`

`R/func_omics_design_shared.R:684`, `omicBatchDeclaration(design, group_column)` returning `list(declared, n_levels, class, group_df_added, residual_df, inestimable_pairs)`; `group_df_added` = rank([groups, batch]) - rank(batch indicators). Its only callers are the KIT-314 tests; D1 reads the six fields and recomputes none.
