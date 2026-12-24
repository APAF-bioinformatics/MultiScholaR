library(testthat)
Sys.setenv(MULTISCHOLAR_E2E_RUV_PANEL = "1")
# In one session, without a load: normalise, differential analysis, normalise again, differential analysis.
zzAgain <- function(omic, ruv, between = character()) {
  done <- FALSE
  skip_if_no_e2e_browser(); tag <- paste0(substr(omic, 1, 5), if (ruv) "R" else "N", length(between)); root <- file.path(tempdir(), paste0("ZZG-", tag)); dir.create(root); app <- zzApp(omic, root); lane <- zzStudy(paste0("g_", tag), omic, seed = 61L); label <- "ZZagain"
  d <- app$start(label); on.exit(try(e2e_stop_driver(d))); zzHead(tag, " between: ", paste(between, collapse = ","))
  e2e_with_failure_artifacts(d, label, {
    app$to_qc(d, lane); e2e_switch_workflow_tab(d, omic, "norm", timeout = 240000L); app$set(d, list(apply_itsd = FALSE, norm_method = "quantile")); if (ruv) app$set(d, list(ruv_design = "groups_all_features", ruv_k_rule = "user", ruv_k_user = 1))
    app$normalise(d, 1L); app$correlation(d, 0.6); app$da(d); cat("first done\n"); first <- zzTables(root)
    if ("report" %in% between) app$report(d, lane, label)
    e2e_switch_workflow_tab(d, omic, "norm", timeout = 240000L); app$normalise(d, 2L); app$correlation(d, 0.6); r <- try(app$da(d)); cat("second done:", !inherits(r, "try-error"), "\n"); zzSameTables(first, zzTables(root), tag); done <<- !inherits(r, "try-error"); zzNotes(d, "end") })
  expect_true(done)
}
test_that("lipid, RUV", zzAgain("lipidomics", TRUE))
test_that("lipid, no RUV", zzAgain("lipidomics", FALSE))
test_that("metab, RUV", zzAgain("metabolomics", TRUE))
test_that("lipid, no RUV, report between", zzAgain("lipidomics", FALSE, "report"))
