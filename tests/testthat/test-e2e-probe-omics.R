library(testthat)

# Metabolites: two assays of synthetic features; the first with a strong hidden factor, the second noise alone.
pr_metab_data <- function(lane) {
  dir <- file.path(testthat::test_path("..", "testdata", "e2e"), lane$fixture_dir)
  set.seed(5)
  for (file in c(lane$seed_file, lane$assay2_file)) {
    n <- 200L
    samples <- c("WT_1", "WT_2", "WT_3", "KO_1", "KO_2", "KO_3")
    base <- stats::rnorm(n, 12, 1.5); effect <- c(stats::rnorm(20L, 0, 1), numeric(n - 20L))
    hidden <- c(1, -1, 1, -1, 1, -1); loading <- stats::rnorm(n, 0, 1.2)
    values <- vapply(seq_along(samples), function(j) round(2^(base + stats::rnorm(n, 0, 0.3) + effect * (j > 3L) +
      if (identical(file, lane$seed_file)) loading * hidden[[j]] else 0), 1), numeric(n))
    colnames(values) <- samples
    prefix <- if (identical(file, lane$seed_file)) "P" else "N"
    utils::write.table(data.frame(Feature.Name = sprintf("Feature_%s%03d", prefix, seq_len(n)), m.z = round(100 + seq_len(n) * 1.37, 4),
      Retention.Time = round(seq_len(n) / 25, 2), Adduct = "[M+H]+", values, check.names = FALSE), file.path(dir, file),
      sep = "\t", quote = FALSE, row.names = FALSE)
  }
}

test_that("metabolites", {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[["metab_lc"]]
  pr_metab_data(lane)
  app <- pr_app("PRmetab", "metabolomics"); driver <- app$driver; omic <- "metabolomics"
  qc <- function(x) e2e_input_id(omic, "qc", x); nm <- function(x) e2e_input_id(omic, "norm", x)
  history <- function() unlist(e2e_digest_r6_state_history(e2e_state_digest(driver), omic))
  norm <- function(design, method) pr_step(app$tag, paste("normalise", method, "ruv", design), {
    e2e_switch_workflow_tab(driver, omic, "norm", timeout = T_)
    e2e_wait_for_selector(driver, "metab-tab-norm", timeout = T_)
    e2e_set_input_and_idle(driver, nm("apply_itsd"), FALSE, timeout = T_)
    e2e_set_input_and_idle(driver, nm("norm_method"), method, timeout = T_)
    e2e_set_input_and_idle(driver, nm("ruv_design"), design, timeout = T_)
    pr_clear(driver)
    e2e_click_testid(driver, "metab-norm-run", timeout = T_)
    Sys.sleep(5); e2e_wait_for_idle(driver, timeout = T_); Sys.sleep(3)
    pr_say(app$tag, "NOTES after normalise: ", substr(pr_notes(driver), 1, 500))
    e2e_set_input_and_idle(driver, nm("norm_qc_tabs"), "Correlation Filtering", timeout = T_)
    e2e_click_input_id(driver, nm("skip_correlation_filter"), timeout = T_)
    Sys.sleep(3); e2e_wait_for_idle(driver, timeout = T_)
    pr_say(app$tag, "history: ", paste(history(), collapse = " "))
    pr_clear(driver)
    e2e_click_norm_export(driver, omic)
    Sys.sleep(3); e2e_wait_for_idle(driver, timeout = T_)
  })
  reset <- function() pr_step(app$tag, "reset normalisation", {
    e2e_switch_workflow_tab(driver, omic, "norm", timeout = T_)
    pr_clear(driver)
    e2e_click_input_id(driver, nm("reset_normalization"), timeout = T_)
    Sys.sleep(4); e2e_wait_for_idle(driver, timeout = T_)
    pr_say(app$tag, "NOTES after reset: ", substr(pr_notes(driver), 1, 500))
    pr_say(app$tag, "history after reset: ", paste(history(), collapse = " "))
  })
  da <- function() pr_step(app$tag, "differential analysis", {
    pr_clear(driver)
    e2e_run_metab_da(driver, timeout = T_)
    Sys.sleep(5); e2e_wait_for_idle(driver, timeout = T_); Sys.sleep(5)
    pr_say(app$tag, "NOTES after DA: ", substr(pr_notes(driver), 1, 600))
  })
  finish <- function(label, save) pr_step(app$tag, paste("summary", label), {
    e2e_switch_workflow_tab(driver, omic, "summary", timeout = T_)
    pr_name(app)
    if (save) pr_button(app, "save")
    pr_button(app, "copy")
    pr_report(app, label)
  })
  e2e_with_failure_artifacts(driver, app$tag, {
    e2e_wait_for_selector(driver, "metab-tab-import", timeout = 60000L)
    e2e_upload_lane_inputs(driver, lane)
    e2e_click_process_import(driver, omic)
    e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = T_)
    e2e_complete_metab_design_from_manifest(driver, lane, timeout = T_)
    e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = T_)
    # intensity filter applied then undone; duplicates never run
    pr_step(app$tag, "intensity filter applied and undone", {
      e2e_switch_workflow_tab(driver, omic, "qc", timeout = T_)
      e2e_set_input_and_idle(driver, qc("metab_qc_tabs"), "Intensity Filter", timeout = T_)
      e2e_click_input_id(driver, qc("intensity-apply_filter"), timeout = T_)
      e2e_wait_for_r6_state(driver, omic, "metab_intensity_filtered", timeout = T_)
      e2e_click_input_id(driver, qc("intensity-revert_filter"), timeout = T_)
      Sys.sleep(4); e2e_wait_for_idle(driver, timeout = T_)
      pr_say(app$tag, "history: ", paste(history(), collapse = " "))
    })
    e2e_run_metab_qc_finalize(driver, timeout = T_)
    e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = T_)
    norm("groups_all_features", "median")
    da()
    finish("A-mixed-k", save = TRUE)
    reset()
    pr_step(app$tag, "leftover: normalisation undone", pr_report(app, "leftover-undone"))
    norm("none", "none")
    pr_step(app$tag, "leftover: new normalisation", pr_report(app, "leftover-new-normalisation"))
    da()
    finish("B-none-without-new-save", save = FALSE)
  })
  expect_true(TRUE)
})

pr_trx_ids <- function(step, input) e2e_input_id("transcriptomics", step, input)
for (e in parse(testthat::test_path("test-e2e-trx-journey.R"))) {
  if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e)
}

test_that("RNA", {
  skip_if_no_e2e_browser()
  dir <- testthat::test_path("..", "testdata", "e2e", "trx_screen")
  design <- utils::read.delim(file.path(dir, "design_matrix.tab"), stringsAsFactors = FALSE)
  omic <- "transcriptomics"
  app <- pr_app("PRtrx", omic); driver <- app$driver
  qc <- function(x) pr_trx_ids("qc", x); nm <- function(x) pr_trx_ids("norm", x)
  history <- function() unlist(e2e_digest_r6_state_history(e2e_state_digest(driver), omic))
  norm <- function(design_id, k = NULL) pr_step(app$tag, paste("normalise ruv", design_id, k %||% ""), {
    e2e_switch_workflow_tab(driver, omic, "norm", timeout = T_)
    e2e_set_input_and_idle(driver, nm("ruv_design"), design_id, timeout = T_)
    if (!is.null(k)) {
      e2e_set_input_and_idle(driver, nm("ruv_k_rule"), "user", timeout = T_)
      e2e_set_input_and_idle(driver, nm("ruv_k_user"), k, timeout = T_)
    } else if (!identical(design_id, "none")) {
      e2e_set_input_and_idle(driver, nm("ruv_k_rule"), "num_sv_be", timeout = T_)
    }
    pr_clear(driver)
    e2e_click_testid(driver, "trx-norm-run", timeout = T_)
    Sys.sleep(5); e2e_wait_for_idle(driver, timeout = T_); Sys.sleep(3)
    pr_say(app$tag, "NOTES after normalise: ", substr(pr_notes(driver), 1, 500))
    pr_say(app$tag, "history: ", paste(history(), collapse = " "))
  })
  reset <- function() pr_step(app$tag, "reset normalisation", {
    e2e_switch_workflow_tab(driver, omic, "norm", timeout = T_)
    pr_clear(driver)
    e2e_click_input_id(driver, nm("reset_normalization"), timeout = T_)
    Sys.sleep(4); e2e_wait_for_idle(driver, timeout = T_)
    pr_say(app$tag, "history after reset: ", paste(history(), collapse = " "))
  })
  da <- function() pr_step(app$tag, "differential analysis", {
    e2e_switch_workflow_tab(driver, omic, "de", timeout = T_)
    pr_clear(driver)
    e2e_click_testid(driver, "trx-da-run", timeout = T_)
    Sys.sleep(5); e2e_wait_for_idle(driver, timeout = T_); Sys.sleep(5)
    pr_say(app$tag, "NOTES after DA: ", substr(pr_notes(driver), 1, 600))
  })
  finish <- function(label, save) pr_step(app$tag, paste("summary", label), {
    e2e_switch_workflow_tab(driver, omic, "summary", timeout = T_)
    pr_name(app)
    if (save) pr_button(app, "save")
    pr_button(app, "copy")
    pr_report(app, label)
  })
  e2e_with_failure_artifacts(driver, app$tag, {
    .e2e_trx_import(driver, file.path(normalizePath(dir), "counts.tsv"), T_)
    e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = T_)
    .e2e_trx_design(driver, design, T_)
    e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = T_)
    pr_step(app$tag, "expression filter applied and undone", {
      e2e_switch_workflow_tab(driver, omic, "qc", timeout = T_)
      e2e_click_testid(driver, "trx-qc-apply-filter", timeout = T_)
      e2e_wait_for_r6_state(driver, omic, "trx_expression_filtered", timeout = T_)
      e2e_click_input_id(driver, qc("filter-revert_filter"), timeout = T_)
      Sys.sleep(4); e2e_wait_for_idle(driver, timeout = T_)
      pr_say(app$tag, "history: ", paste(history(), collapse = " "))
    })
    e2e_set_input_and_idle(driver, qc("trx_qc_tabs"), "Finalize QC", timeout = T_)
    e2e_click_input_id(driver, qc("s4_finalize-finalize_qc"), timeout = T_)
    e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = T_)
    norm("groups_all_features", k = 1)
    reset()
    norm("none")
    da()
    finish("A-ruv-undone-then-none", save = TRUE)
    reset()
    norm("groups_all_features", k = 1)
    pr_step(app$tag, "leftover: new normalisation", pr_report(app, "leftover-new-normalisation"))
    da()
    finish("B-factors-without-new-save", save = FALSE)
    reset()
    norm("groups_all_features")
    da()
    finish("C-estimated-k", save = TRUE)
    reset()
    norm("groups_all_features", k = 2)
    da()
    finish("D-typed-k2", save = TRUE)
  })
  expect_true(TRUE)
})
