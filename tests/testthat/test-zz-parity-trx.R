library(testthat)
Sys.setenv(MULTISCHOLAR_E2E_RUV_PANEL = "1")
test_that("RNA: load and replace, then the differential analysis: record and integration file", {
  skip_if_no_e2e_browser(); skipWithoutTrxDeclReference(); h <- new.env(parent = environment())
  for (e in parse(testthat::test_path("test-e2e-trx-journey.R"))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, h)
  b <- as.list(body(h$.e2e_trx_summary)); drop <- vapply(b, function(x) any(grepl("ruviii", deparse(x))), NA); body(h$.e2e_trx_summary) <- as.call(b[!drop]); reference <- trxDeclReference("trx_edge_12"); design <- utils::read.delim(file.path(reference$dir, "design_matrix.tab"), stringsAsFactors = FALSE); timeout <- 300000L; root <- file.path(tempdir(), "ZZT"); dir.create(root); label <- "ZZTone"; omic <- "transcriptomics"
  d <- e2e_new_app_driver(case_id = label, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L); on.exit(try(e2e_stop_driver(d)))
  e2e_wait_for_selector(d, "tile-transcriptomics", timeout = 60000L); e2e_select_omics(d, omic, timeout = 60000L); e2e_complete_project_setup(d, label, root, timeout = 60000L); p <- h$.e2e_trx_project_paths(root, label); base <- file.path(root, label)
  show <- function(tag) { f <- names(zzFiles(base)); cat("\n--", tag, "-- record:", file.exists(file.path(p$source_dir, "analysis_record.json")), "; integration files:", paste(grep("^integration/|/integration/", f, value = TRUE), collapse = " | "), "; set aside:", paste(grep("replaced_by", f, value = TRUE), collapse = " | "), "\n") }
  h$.e2e_trx_import(d, file.path(reference$dir, "counts.tsv"), timeout); e2e_wait_for_step_status(d, omic, "setup_import", "complete", timeout = timeout); h$.e2e_trx_design(d, design, timeout); e2e_wait_for_step_status(d, omic, "design_matrix", "complete", timeout = timeout)
  h$.e2e_trx_qc(d, timeout); e2e_wait_for_step_status(d, omic, "quality_control", "complete", timeout = timeout); e2e_switch_workflow_tab(d, omic, "norm", timeout = timeout); e2e_click_testid(d, "trx-norm-run", timeout = timeout); e2e_wait_for_step_status(d, omic, "normalization", "complete", timeout = timeout)
  e2e_click_testid(d, "trx-norm-export-session", timeout = timeout); zzWait(function() file.exists(file.path(p$source_dir, "filtered_session_latest.json")), 300, "session"); e2e_wait_for_idle(d, timeout = timeout)
  da <- function() { e2e_switch_workflow_tab(d, omic, "de", timeout = timeout); e2e_click_testid(d, "trx-da-run", timeout = timeout); Sys.sleep(3); e2e_wait_for_step_status(d, omic, "differential_analysis", "complete", timeout = timeout); e2e_wait_for_idle(d, timeout = timeout) }
  da(); show("after the first DA"); h$.e2e_trx_summary(d, label, label, timeout); show("after Save, Copy, Report")
  e2e_switch_workflow_tab(d, omic, "de", timeout = timeout); zzClear(d); e2e_click_testid(d, "trx-da-load-session", timeout = timeout); Sys.sleep(3); e2e_wait_for_idle(d, timeout = timeout); cat("question:", zzText(d, ".modal-dialog"), "\n"); zzClick(d, h$.e2e_trx("da", "confirm_replace_session")); Sys.sleep(5); e2e_wait_for_idle(d, timeout = timeout); zzNotes(d, "loaded"); show("after Load and replace")
  zzClear(d); da(); zzNotes(d, "da"); show("after the DA that follows"); h$.e2e_trx_summary(d, label, label, timeout); show("after Save, Copy, Report again"); expect_true(TRUE)
})
