# probe: unmarked declared RUV designs on the run path (factors and results), run unchanged on staging and on the head.
for (expression in parse(testthat::test_path("test-kit129-run-path.R"))) {
    if (is.call(expression) && identical(expression[[1L]], as.name("<-")) && grepl("^kit129", deparse(expression[[2L]])[[1L]])) eval(expression)
}
um <- function(...) cat("UMK", ..., "\n")
umd <- function(x) digest::digest(x)
umTry <- function(tag, code) tryCatch(code, error = function(e) um(tag, "ERROR", gsub("[\r\n]+", " ", conditionMessage(e))))
umDesign <- function(design) { design <- as.data.frame(design); design$sample_role <- NULL; design }

test_that("probe: classic proteomics and limpa declared designs", {
    contrast <- "a=grouptreated-groupcontrol"
    for (ruv in c("groups_all_features", "first_pass_nulls")) umTry(paste("prot", ruv), {
        out <- kit129ProtRunPath(c(kit129ProtParameters(), list(ruv_design = ruv, ruv_k_rule = "user", ruv_k_seed = NULL)), contrast)
        um("prot", ruv, "normalised", umd(out$normalised@protein_quant_table))
        um("prot", ruv, "corrected", umd(out$state@protein_quant_table))
        um("prot", ruv, "factors", umd(umDesign(out$state@design_matrix)), umd(out$state@args$ruvCovariates))
        um("prot", ruv, "results", umd(out$table))
    })
    for (rule in c("all_features", "first_pass_drop_top_25")) umTry(paste("limpa", rule), {
        sim <- kit129LimpaSimulate(129L, proteins = 120L, per_group = 5L)
        quantified <- kit129Quiet(kit129LimpaQuantify(sim, "fastlimpadpc"))
        parameters <- if (identical(rule, "all_features")) resolveDIARuvCovariatesParameters(list(), "group",
            ruv_control_rule = "all_features", ruv_k_seed = 77L) else diaRuvCovariatesRequestParameters(list(), "group",
            list(ruv_mode = "covariates", ruv_control_rule = rule, ruv_k_rule = "user", ruv_k = 1L))
        manager <- kit129LimpaManager(quantified)
        contrast <- "B_vs_A=groupB-groupA"
        kit129Quiet(withDIAStateScope(manager, function() {
            run <- computeDIAReferenceRuvCovariates(manager, getDIAStateReference(manager), parameters)
            final <- run$value$final
            da <- computeDIAReferenceDaContrast(manager, final, kit129DaStep(manager, final, contrast), "limpa")$run$value
            state <- readDIAExecutionComponents(manager, final)
            assign("limpa_out", list(k = run$value$best_k, W = run$value$W, E = state@args$limpa_dpc_quant_results$quantified_elist$E,
                design = state@design_matrix, table = kit129DaTable(manager, da, "Protein.Ids")), envir = globalenv())
        }))
        out <- get("limpa_out", envir = globalenv())
        um("limpa", rule, "normalised", umd(out$E))
        um("limpa", rule, "factors", umd(out$k), umd(out$W), umd(umDesign(out$design)))
        um("limpa", rule, "results", umd(out$table))
    })
    expect_true(TRUE)
})

test_that("probe: lipidomics, metabolomics and transcriptomics declared designs", {
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    for (omic in c("lipidomics", "metabolomics")) for (ruv in c("groups_all_features", "first_pass_nulls")) umTry(paste(omic, ruv), {
        run <- kit129OmicsRunPath(omic, kit129OmicsRuvParameters(ruv))
        state <- run$da$results
        um(omic, ruv, "factors", umd(run$ruv$value$control_count), umd(run$ruv$value$ruv_replicate_structure))
        for (name in sort(names(state))) if (is.data.frame(state[[name]])) um(omic, ruv, "results", name, umd(as.data.frame(state[[name]])))
        direct <- kit129Quiet(runOmicsRuvFactors(run$fixture$object, ruv, 1L, "user"))
        um(omic, ruv, "W", umd(lapply(direct$factors, `[[`, "W")))
    })
    for (ruv in c("groups_all_features", "first_pass_nulls")) umTry(paste("trx", ruv), {
        fixture <- kit129TrxOwner()
        owner <- fixture$owner
        design <- trxRuvDesignParameters(ruv, 1L, "user")
        run <- kit129Quiet(runTrxReferenceRuvs(owner, NULL, list(), design_parameters = design))
        filtered <- trxAssayInputs(withWorkflowStateScope(owner, function() readTrxWorkflowState(owner, "trx_qc_complete")))
        log_cpm <- withWorkflowStateScope(owner, function() trxSavedMatrix(owner, run$logcpm$value$log_cpm))
        choice <- kit129Quiet(trxChooseRuvDesign(filtered, design))
        s <- kit129Quiet(trxRuvFactors(filtered$counts, log_cpm, filtered$design, choice$chosen$control_genes, choice$chosen$k,
            choice$ruv_design$method))
        um("trx", ruv, "normalised", umd(log_cpm), umd(s$ruvs_counts))
        um("trx", ruv, "factors", umd(s$W))
        da <- kit129Quiet(runTrxReferenceDaAnalysis(owner, getWorkflowStateReference(owner), list(da_q_val_thresh = 0.05,
            treat_lfc_cutoff = 1), fixture$workflow$contrasts_tbl))
        um("trx", ruv, "results", umd(trxDeclValue(owner, da$manifest$results[[1L]]$products$da_contrast)$assays[[1L]]$results$top_table))
    })
    expect_true(TRUE)
})
