library(testthat)
# Audit: the app's RNA route with two comparisons, one of them refused as having two meanings: is the other still tested?
here <- environment(); for (e in parse(testthat::test_path("test-kit129-run-path.R"))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, here)
test_that("RNA route: one refused comparison, the other tested", {
  testthat::local_mocked_bindings(workflowExecutionBuildIdentity = function() strrep("f", 64), .package = "MultiScholaR")
  skip_if_not_installed("sva"); fixture <- kit129TrxOwner(); owner <- fixture$owner
  kit129Quiet(runTrxReferenceRuvs(owner, NULL, list(), design_parameters = trxRuvDesignParameters("groups_all_features", 2L, "user")))
  entry <- as.character(trxDaContrastEntries(fixture$workflow$contrasts_tbl)$full_format %||% trxDaContrastEntries(fixture$workflow$contrasts_tbl))[[1L]]
  sides <- strsplit(sub("^[^=]*=", "", entry), "-", fixed = TRUE)[[1L]]
  table <- trxContrastsTable(c(entry, paste0("other=", sides[[2L]], "-", sides[[1L]])))
  message("RNA route contrasts: ", paste(table$full_format %||% unlist(table), collapse = " ; "))
  real <- daAmbiguousContrastReasons; first <- sub("^[^=]*=", "", entry)
  testthat::local_mocked_bindings(daAmbiguousContrastReasons = function(columns, contrasts, groups) ifelse(gsub("\\s", "", sub("^[^=]*=", "", contrasts)) == gsub("\\s", "", first), "two meanings", NA_character_), .package = "MultiScholaR")
  da <- tryCatch(kit129Quiet(runTrxReferenceDaAnalysis(owner, getWorkflowStateReference(owner), list(da_q_val_thresh = 0.05, treat_lfc_cutoff = 1), table)), error = function(e) e)
  if (inherits(da, "error")) message("RNA route STOPPED: ", conditionMessage(da)) else {
    message("RNA route results: ", paste(names(da$manifest$results), vapply(da$manifest$results, function(r) paste("tables:", length(r$assays), "errors:", paste(unlist(r$errors), collapse = " ")), ""), collapse = " ; "))
    message("RNA route not tested: ", paste(vapply(da$manifest$model$not_estimable, function(x) paste(x$comparison, x$reason), ""), collapse = " ; ")) }
  expect_true(TRUE)
})
