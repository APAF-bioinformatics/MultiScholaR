# KIT-303 stage 1: the limpa code read and the callers read (code reads; no run)

## Limpa correction mode (VAL-489 (3))

READ at staging `0f50bf38f` (code identical to `772ef79b8` on these paths) and limpa 1.4.2 (the lock pins 1.4.2,
`packaging/multischolar.lock.json`; source `R/dpcDE.R`, `R/voomaLmFitWithImputation.R` of that version, from a copy kept
in the session scratchpad; the library on this laptop is 1.4.0 and is not used):

1. **Where the correction is applied.** `diaRuvCovariatesOperation` (`R/utils_workflow_dia_products.R:1339`): in
   `ruv_mode == "correction"` the RUV-III adjusted matrix (`factors$adjusted`, Y - W alpha) replaces `E` of the owned
   DPC EList (`:1388-1393`); the DPC standard errors and observation counts are kept; the design carries no W terms
   (`:1379-1384`, comment). The test then fits the plain formula on the corrected EList: `limpa::dpcDE(elist,
   design_for_dpcde, plot = FALSE, block = block)` (`R/func_prot_da_model_methods.R:~359`), then
   `convertDpcDAToStandardFormat` (`R/func_prot_limpa_da_helpers.R:17`: `contrasts.fit`, then
   `moderateDpcDaContrastFit`, `:73` `limma::eBayes(trend, robust)`).
2. **The residual df that `dpcDE` returns.** `dpcDE` = `voomaLmFitWithImputation(y, imputed = !n.observations, design,
   predictor = log(standard.error + 1e-6))`. It fits `lmFit(y, design, weights)` (nominal residual df = samples minus
   design rank) and then lowers `fit$df.residual` only for proteins whose fitted values are not influenced by
   imputed observations ("Correct for loss of residual degrees of freedom from imputed values", `DFLoss` branch;
   `fit$df.residual[HasImp] <- fitNA$df.residual`). **There is no allowance anywhere for factors removed upstream of
   the EList.** The correction mode therefore has the structural property of the legacy test: the EList's E has had k
   directions removed from each protein's within-set space and `dpcDE` counts df as if not.
3. **Verdict: CONFIRMED** (the same defect, in the form "nominal df, deflated variance"). **One reading question for
   the coordinator:** P-L's withdrawal clause says it is withdrawn "if df is already lowered for imputed values". The
   df is lowered for imputed values (item 2), but for a different quantity (observations that are wholly imputed), not
   for k. I read the clause as intended for "an allowance for k", which is absent, and do NOT withdraw P-L; its
   predictions stand as committed. If the clause is meant literally, P-L is withdrawn and the limpa cells are
   measured without a prediction.
4. **Where an adjustment would go.** Between `dpcDE` and `eBayes`: in `moderateDpcDaContrastFit` before `limma::eBayes`
   (`func_prot_limpa_da_helpers.R:~73`), on the contrasted fit's `df.residual` and `sigma` (both kept by `contrasts.fit`),
   for the `correction` mode only (`func_prot_da_model_methods.R:323-327` identifies it). The covariates mode
   (declared) uses the same function with W in the design and no adjustment.

## Callers of the legacy test (section 3 grep) and k on the object

- `runTestsContrasts(` is called at `R/func_prot_da_model_methods.R:410` (live: the `ProteinQuantitativeData` method),
  `R/func_prot_da_model_wrapper.R:211` (`daAnalysisWrapperFunction`, `:5`; **the ticket cited `func_prot_da_wrapper.R`,
  which does not exist**), `R/func_prot_da_compat.R:120`, `R/func_prot_s4_da_methods.R:210`
  (`.differentialAbundanceAnalysisHelperProteomicsLegacy`, `:4`; it refuses objects that declare RUV factors in the model,
  `refuseProtRuvModelObject`, `:19`), `R/func_lipid_s4_da_analysis_methods.R:156` (S4 helper for `LipidomicsAssayData`, `:47`,
  called at `:25`) and `R/func_metab_s4_da_methods.R:160` (`MetaboliteAssayData`, `:49`, called at `:27`).
  Those lipid/metab S4 helpers call `runTestsContrasts` on `lipid_data[[1]]` / the metabolite matrix, a separate path from
  `runLipidsDA` / `runMetabolitesDA` (which use `runTestsContrastsLipidDA` / `MetabDA`). Which of these paths the GUI and
  worker reach for each omic is NOT settled by this grep (`runLipidsDA` has no caller in `R/` besides its definition and the
  ticket's scripts, so it is reached through another route, e.g. by name from a workflow operation). To be settled at the
  start of stage 4, with the replay paths; recorded here as open, not assumed live or dead.
- **k on the proteomics object:** `updateParamInObject` writes `ruv_grouping_variable`, `ruv_number_k` and `ctrl` into
  `theObject@args[[<second-level function name>]]` (`R/func_general_parameter_helpers.R:95-103`, called at
  `R/func_prot_s4_norm_methods.R:247-249`); no code in the DA methods reads these args today (grep). Whether they survive
  the later steps to the DA object on every path (worker, replay) and cannot be stale after a re-run is **not yet confirmed**;
  to be confirmed in stage 4 (no run).
