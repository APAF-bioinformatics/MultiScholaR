# Audit probe (synthetic data only): the cases test-audit-r4-real.R could not set up (undone RUV, designs without factors).
r4r <- new.env(parent = environment())
for (e in parse(testthat::test_path("test-audit-r4-real.R"))) if (is.call(e) && (identical(e[[1L]], as.name("<-")) || identical(e[[1L]], as.name("for"))) &&
    !grepl("test_that", paste(deparse(e), collapse = " "))) eval(e, r4r)
with(r4r, {
    code <- deparse(r4_omics); code <- gsub("selectDIAStateReference(fx$owner, first)", "selectDIAStateReference(fx$owner, begun)", code, fixed = TRUE)
    code <- gsub("first <- withWorkflowStateScope", "begun <- fx$owner$current_state; first <- withWorkflowStateScope", code, fixed = TRUE)
    r4_omics <- eval(parse(text = code))
})
test_that("prot none", r4r$r4_try("prot-none", r4r$r4_prot("prot-none", list(c(r4r$r4$kit129ProtParameters("automatic"),
    list(ruv_design = "none", ruv_k_rule = NULL, ruv_k_seed = NULL))))))
test_that("prot batch", r4r$r4_try("prot-batch-model", r4r$r4_prot("prot-batch-model", list(c(r4r$r4$kit129ProtParameters("automatic"),
    list(ruv_design = "batch_in_model", ruv_k_rule = NULL, ruv_k_seed = NULL, ruv_batch_column = "batch"))), batch = TRUE)))
for (omic in c("lipidomics", "metabolomics")) local({ omic <- omic
    test_that(paste(omic, "undone"), r4r$r4_try(paste0(omic, "-k1-undone"), r4r$r4_omics(omic, paste0(omic, "-k1-undone"), r4r$r4$kit129OmicsRuvParameters(), undone = TRUE)))
})
test_that("trx sentence", {
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    fx <- r4r$r4$kit129TrxOwner(env = environment())
    r4r$r4$kit129Quiet(runTrxReferenceRuvs(fx$owner, NULL, list(), design_parameters = trxRuvDesignParameters("groups_all_features", NULL, "num_sv_be")))
    p <- withr::local_tempfile(fileext = ".json"); writeWorkflowAnalysisRecord(fx$owner, p)
    cat("R4TRX|", workflowRuvDesignSummary(jsonlite::read_json(p, simplifyVector = FALSE))$methods, "\n"); succeed()
})
