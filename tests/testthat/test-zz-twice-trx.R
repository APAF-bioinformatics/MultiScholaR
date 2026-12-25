library(testthat)
Sys.setenv(MULTISCHOLAR_E2E_RUV_PANEL = "1")
test_that("RNA twice", {
  skip_if_no_e2e_browser(); skipWithoutTrxDeclReference(); h <- new.env(parent = environment())
  for (e in parse(testthat::test_path("test-e2e-trx-journey.R"))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, h)
  reference <- trxDeclReference("trx_edge_12"); design <- utils::read.delim(file.path(reference$dir, "design_matrix.tab"), stringsAsFactors = FALSE)
  timeout <- 300000L; root <- file.path(tempdir(), "ZZW-trx"); dir.create(root); label <- "ZZWtrx"; omic <- "transcriptomics"
  d <- e2e_new_app_driver(case_id = label, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L); on.exit(try(e2e_stop_driver(d)))
  e2e_wait_for_selector(d, "tile-transcriptomics", timeout = 60000L); e2e_select_omics(d, omic, timeout = 60000L); e2e_complete_project_setup(d, label, root, timeout = 60000L)
  p <- h$.e2e_trx_project_paths(root, label)
  h$.e2e_trx_import(d, file.path(reference$dir, "counts.tsv"), timeout); e2e_wait_for_step_status(d, omic, "setup_import", "complete", timeout = timeout)
  h$.e2e_trx_design(d, design, timeout); e2e_wait_for_step_status(d, omic, "design_matrix", "complete", timeout = timeout)
  h$.e2e_trx_qc(d, timeout); e2e_wait_for_step_status(d, omic, "quality_control", "complete", timeout = timeout)
  normalise <- function() {
    e2e_switch_workflow_tab(d, omic, "norm", timeout = timeout); Sys.sleep(3)
    for (v in list(list("ruv_design", "groups_all_features"), list("ruv_k_rule", "user"), list("ruv_k_user", 1))) try(e2e_set_input_and_idle(d, e2e_input_id(omic, "norm", v[[1]]), v[[2]], timeout = 60000L))
    zzClear(d); e2e_click_testid(d, "trx-norm-run", timeout = timeout)
    zzWaitNote(d, "Normali[sz]ation.*(complete|finished)|RUV.*complete|Error", 600, "the normalisation"); Sys.sleep(8); e2e_wait_for_idle(d, timeout = timeout); zzNotes(d, "normalised")
  }
  da <- function(tag) {
    e2e_switch_workflow_tab(d, omic, "de", timeout = timeout); unlink(zzDaFiles(p$da_output_dir)); zzClear(d); e2e_click_testid(d, "trx-da-run", timeout = timeout)
    ok <- tryCatch({ zzWait(function() length(zzDaFiles(p$da_output_dir)) > 0L, 420, "the analysis tables"); TRUE }, error = function(e) FALSE)
    Sys.sleep(15); e2e_wait_for_idle(d, timeout = timeout); zzNotes(d, tag); cat("analysis", tag, "done:", ok, "\n"); ok
  }
  cat("da dir:", p$da_output_dir, "\n")
  normalise(); first <- da("first"); t1 <- zzTables(p$da_output_dir)
  normalise(); second <- da("second"); t2 <- zzTables(p$da_output_dir)
  zzSameTables(t1, t2, "RNA one against two normalisations")
  expect_true(first); expect_true(second); expect_gt(length(t1), 0L); expect_identical(t2, t1)
})
