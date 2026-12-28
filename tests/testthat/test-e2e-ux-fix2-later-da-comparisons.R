library(testthat)

# In the running app: after an analysis the comparisons are changed and saved on Design. The volcano, heat map and table
# keep offering what the analysis tested, show no R error, Save Heatmap works, and the next run tests the new ones.
# RUV choice: "skip" with the page's own control (proteomics, lipidomics, metabolomics); transcriptomics keeps the page's
# own default, printed below. Synthetic lanes only.

.uxc_js <- function(driver, script) driver$get_js(script)
.uxc_text <- function(driver, suffix) gsub("[[:space:]]+", " ", paste(.uxc_js(driver, sprintf(
  "(function(){var e=document.querySelector('[id$=\"%s\"]'); return e ? e.innerText : 'absent';})()", suffix)), collapse = ""))
.uxc_id <- function(driver, suffix) .uxc_js(driver, sprintf(
  "(function(){var e=document.querySelector('[id$=\"%s\"]'); return e ? e.id : '';})()", suffix))
.uxc_offered <- function(driver, suffix) paste(.uxc_js(driver, sprintf(paste(
  "(function(){var e=document.querySelector('select[id$=\"%s\"]'); if (!e) return 'absent';",
  "var o = e.selectize ? Object.keys(e.selectize.options) : Array.from(e.options).map(function(x){return x.value;});",
  "return o.slice().sort().join(' | ');})()"), suffix)), collapse = "")
.uxc_notes <- function(driver) gsub("[[:space:]]+", " ", paste(.uxc_js(driver,
  "Array.from(document.querySelectorAll('.shiny-notification')).map(function(e){return e.innerText;}).join(' | ')"), collapse = ""))
# Text of the outputs that hold an R error (a validation message has its own class).
.uxc_errors <- function(driver) gsub("[[:space:]]+", " ", paste(.uxc_js(driver, paste(
  "Array.from(document.querySelectorAll('.shiny-output-error:not(.shiny-output-error-validation)'))",
  ".map(function(e){return e.id.replace(/^.*-/, '') + ': ' + e.innerText;}).filter(function(t){return !/: $/.test(t);}).join(' | ')")),
  collapse = ""))

# What the interactive volcano has drawn: its page sits in a frame, whose text is empty, so the drawn marks are counted.
.uxc_drawn <- function(driver) as.integer(.uxc_js(driver, paste(
  "(function(){var b=document.querySelector('[id$=\"-volcano_glimma\"]'); if (!b) return -1;",
  "var count=function(root){var n=root.querySelectorAll('canvas, svg path, svg circle').length;",
  "root.querySelectorAll('iframe').forEach(function(f){if (f.contentDocument) n+=count(f.contentDocument);}); return n;};",
  "return count(b);})()")))

.uxc_settle <- function(driver) {
  e2e_wait_for_idle(driver, timeout = 240000L)
  Sys.sleep(3)
  e2e_wait_for_idle(driver, timeout = 240000L)
}

.uxc_views <- function(app, state) {
  driver <- app$driver
  e2e_switch_workflow_tab(driver, app$omic, app$da_tab, timeout = 120000L)
  .uxc_settle(driver)
  tabs <- MultiScholaR:::omicGuiConfig(app$omic)$da$tabs
  seen <- list()
  for (view in names(tabs)) {
    e2e_set_input_and_idle(driver, .uxc_id(driver, "-da_results_tabs"), tabs[[view]], timeout = 240000L)
    .uxc_settle(driver)
    seen[[view]] <- .uxc_offered(driver, paste0("-", view, "_contrast"))
    shown <- switch(view, volcano = .uxc_text(driver, "-volcano_glimma"), heatmap = .uxc_text(driver, "-heatmap_plot"),
      table = paste(.uxc_text(driver, "-da_summary_stats"), "//", substr(.uxc_text(driver, "-da_results_table"), 1L, 200L)))
    errors <- .uxc_errors(driver)
    if (identical(view, "volcano")) {
      drawn <- e2e_read_until(function() .uxc_drawn(driver), function(n) n > 0L, 60000L)
      cat("UXC", app$omic, state, "volcano marks drawn:", drawn, "\n")
      expect_gt(drawn, 0L)
    }
    cat("UXC", app$omic, state, view, "| offered:", seen[[view]], "| errors:", errors, "| shows:", substr(shown, 1L, 260L), "\n")
    expect_identical(errors, "", info = paste(app$omic, state, view))
    expect_false(grepl("Error|absent or ambiguous", shown), info = paste(app$omic, state, view, shown))
    if (identical(view, "heatmap")) {
      driver$run_js("if (window.Shiny) $('.shiny-notification .close, .shiny-notification-close').click();")
      e2e_click_input_id(driver, .uxc_id(driver, "-save_heatmap"), timeout = 120000L)
      .uxc_settle(driver)
      note <- .uxc_notes(driver)
      cat("UXC", app$omic, state, "Save Heatmap:", substr(note, 1L, 300L), "\n")
      expect_false(grepl("Error|absent or ambiguous", note), info = paste(app$omic, state, "Save Heatmap"))
    }
  }
  cat("UXC", app$omic, state, "status:", substr(.uxc_text(driver, "-da_status"), 1L, 300L), "\n")
  unlist(seen)
}

# The saved comparisons become exactly `pairs` (each c(group1, group2)).
.uxc_compare <- function(app, pairs) {
  driver <- app$driver
  builder <- function(input) e2e_input_id(app$omic, "design", paste0("builder-", input))
  e2e_switch_workflow_tab(driver, app$omic, app$design_tab, timeout = 120000L)
  .uxc_settle(driver)
  e2e_set_input_and_idle(driver, builder("main_tabs"), "Contrasts", timeout = 120000L)
  repeat {
    held <- .uxc_js(driver, paste(
      "(function(){var a=document.querySelector('[onclick*=\"remove_contrast\"]'); if (!a) return '';",
      "var m=a.getAttribute('onclick').match(/([A-Za-z0-9_]+[.]vs[.][A-Za-z0-9_]+)/); return m ? m[1] : 'unread';})()"))
    if (!nzchar(held)) break
    stopifnot(!identical(held, "unread"))
    driver$run_js(sprintf("Shiny.setInputValue('%s', '%s', {priority: 'event'});", builder("remove_contrast"), held))
    .uxc_settle(driver)
  }
  for (pair in pairs) {
    e2e_set_selectize_values(driver, builder("contrast_group1"), pair[[1L]], timeout = 60000L, multiple = FALSE)
    e2e_set_selectize_values(driver, builder("contrast_group2"), pair[[2L]], timeout = 60000L, multiple = FALSE)
    e2e_click_input_id(driver, builder("add_contrast"), timeout = 60000L)
    .uxc_settle(driver)
  }
  e2e_click_input_id(driver, builder("save_results"), timeout = 120000L)
  .uxc_settle(driver)
  file <- file.path(app$source_dir, "contrast_strings.tab")
  cat("UXC", app$omic, "saved:", if (file.exists(file)) paste(readLines(file), collapse = " ") else "(no file)",
    "| said:", substr(.uxc_notes(driver), 1L, 300L), "\n")
}

.uxc_run <- function(app) {
  e2e_switch_workflow_tab(app$driver, app$omic, app$da_tab, timeout = 120000L)
  .uxc_settle(app$driver)
  app$run()
  Sys.sleep(5)
  e2e_wait_for_idle(app$driver, timeout = 600000L)
  Sys.sleep(5)
  .uxc_settle(app$driver)
}

.uxc_journey <- function(omic, lane_id) {
  skip_if_no_e2e_browser()
  trx <- identical(omic, "transcriptomics")
  case_id <- paste0("UXC-", omic)
  root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  if (trx) {
    skipWithoutTrxDeclReference()
    reference <- trxDeclReference("trx_edge_12")
    design <- utils::read.delim(file.path(reference$dir, "design_matrix.tab"), stringsAsFactors = FALSE)
    groups <- c("Sera", "RPMI")
  } else {
    lane <- read_e2e_manifest()[[lane_id]]
    groups <- unique(e2e_read_lane_design(lane)$group)[1:2]
  }
  driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver))
  app <- list(driver = driver, omic = omic, da_tab = if (identical(omic, "proteomics")) "differential_expression" else "de",
    design_tab = if (identical(omic, "proteomics")) "design_matrix" else "design",
    source_dir = file.path(e2e_project_base_dir(root, case_id), "scripts", omic))
  app$run <- function() {
    if (trx) e2e_click_testid(driver, "trx-da-run", timeout = 120000L) else e2e_click_da_run(driver, omic, timeout = 240000L)
    if (identical(omic, "proteomics")) {
      e2e_click_optional_input_id(driver, e2e_input_id("proteomics", "da", "acknowledge_qvalue_warning"), timeout = 5000L)
    }
  }
  e2e_with_failure_artifacts(driver, case_id, {
    e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
    e2e_select_omics(driver, omic, timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
    if (trx) {
      .e2e_uxc_trx_to_da(driver, file.path(reference$dir, "counts.tsv"), design)
    } else if (identical(omic, "proteomics")) {
      e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
      guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, case_id))
      e2e_upload_lane_inputs(driver, lane)
      e2e_click_process_import(driver, omic)
      e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = 180000L)
      e2e_complete_prot_design_from_manifest(driver, lane, timeout = 180000L)
      e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = 180000L)
      e2e_run_prot_dia_qc(driver, timeout = 240000L)
      e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = 240000L)
      e2e_run_prot_dia_normalization_export(driver, timeout = 240000L)
    } else {
      lipid <- identical(omic, "lipidomics")
      e2e_wait_for_selector(driver, if (lipid) "lipid-tab-import" else "metab-tab-import", timeout = 60000L)
      e2e_upload_lane_inputs(driver, lane)
      e2e_click_process_import(driver, omic)
      e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = 180000L)
      if (lipid) e2e_complete_lipid_design_from_manifest(driver, lane, timeout = 180000L) else
        e2e_complete_metab_design_from_manifest(driver, lane, timeout = 180000L)
      e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = 180000L)
      if (lipid) e2e_run_lipid_qc_finalize(driver, timeout = 240000L) else e2e_run_metab_qc_finalize(driver, timeout = 240000L)
      e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = 240000L)
      if (lipid) e2e_run_lipid_normalization_export(driver, timeout = 240000L) else
        e2e_run_metab_normalization_export(driver, timeout = 240000L)
    }
    one <- list(groups)
    other <- list(rev(groups))
    both <- c(one, other)
    .uxc_compare(app, one)
    .uxc_run(app)
    tested <- .uxc_views(app, "run 1")
    expect_false("absent" %in% tested)

    .uxc_compare(app, other)
    expect_identical(.uxc_views(app, "reversed"), tested)
    .uxc_compare(app, both)
    expect_identical(.uxc_views(app, "added"), tested)
    .uxc_compare(app, list())
    expect_identical(.uxc_views(app, "all removed"), tested)

    .uxc_compare(app, both)
    .uxc_run(app)
    second <- .uxc_views(app, "run 2, two comparisons")
    expect_match(second[[1L]], " | ", fixed = TRUE)
    .uxc_compare(app, one)
    expect_identical(.uxc_views(app, "one removed"), second)
    .uxc_run(app)
    third <- .uxc_views(app, "run 3, one comparison")
    expect_identical(third, tested)
  })
}

.e2e_uxc_trx_to_da <- function(driver, counts, design) {
  id <- function(step, input) e2e_input_id("transcriptomics", step, input)
  builder <- function(input) id("design", paste0("builder-", input))
  timeout <- 300000L
  e2e_wait_for_selector(driver, "trx-tab-import", timeout = timeout)
  e2e_upload_file(driver, id("import", "assay1_file_std"), counts)
  e2e_wait_for_idle(driver, timeout = timeout)
  e2e_click_testid(driver, "trx-import-process", timeout = timeout)
  e2e_wait_for_step_status(driver, "transcriptomics", "setup_import", "complete", timeout = timeout)
  e2e_switch_workflow_tab(driver, "transcriptomics", "design", timeout = timeout)
  e2e_wait_for_selector(driver, "trx-tab-design", timeout = timeout)
  e2e_set_input_and_idle(driver, builder("main_tabs"), "Factors", timeout = timeout)
  for (group in c("RPMI", "Sera")) {
    e2e_set_input_and_idle(driver, builder("new_factor"), group, timeout = timeout)
    e2e_click_input_id(driver, builder("add_factor"), timeout = timeout)
  }
  e2e_set_input_and_idle(driver, builder("main_tabs"), "Assign Metadata", timeout = timeout)
  available <- e2e_selectize_option_values(driver, builder("selected_runs"), timeout = timeout)
  for (group in c("RPMI", "Sera")) {
    e2e_set_selectize_values(driver, builder("selected_runs"),
      e2e_match_available_values(design$Run[design$group == group], available), timeout = timeout)
    e2e_wait_for_input_id(driver, builder("replicate_start"), timeout = timeout)
    e2e_set_selectize_values(driver, builder("factor1_select"), group, timeout = timeout, multiple = FALSE)
    e2e_click_input_id(driver, builder("assign_metadata"), timeout = timeout)
  }
  e2e_set_input_and_idle(driver, builder("main_tabs"), "Contrasts", timeout = timeout)
  e2e_set_selectize_values(driver, builder("contrast_group1"), "Sera", timeout = timeout, multiple = FALSE)
  e2e_set_selectize_values(driver, builder("contrast_group2"), "RPMI", timeout = timeout, multiple = FALSE)
  e2e_click_input_id(driver, builder("add_contrast"), timeout = timeout)
  e2e_click_input_id(driver, builder("save_results"), timeout = timeout)
  e2e_wait_for_step_status(driver, "transcriptomics", "design_matrix", "complete", timeout = timeout)
  e2e_switch_workflow_tab(driver, "transcriptomics", "qc", timeout = timeout)
  e2e_wait_for_selector(driver, "trx-tab-qc", timeout = timeout)
  e2e_click_testid(driver, "trx-qc-apply-filter", timeout = timeout)
  e2e_wait_for_r6_state(driver, "transcriptomics", "trx_expression_filtered", timeout = timeout)
  e2e_set_input_and_idle(driver, id("qc", "trx_qc_tabs"), "Finalize QC", timeout = timeout)
  e2e_click_input_id(driver, id("qc", "s4_finalize-finalize_qc"), timeout = timeout)
  e2e_wait_for_step_status(driver, "transcriptomics", "quality_control", "complete", timeout = timeout)
  e2e_switch_workflow_tab(driver, "transcriptomics", "norm", timeout = timeout)
  cat("UXC transcriptomics RUV choice on the page:", paste(driver$get_js(
    "(function(){var e=document.querySelector('input[name$=\"ruv_mode\"]:checked'); return e ? e.value : 'no ruv_mode control';})()"),
    collapse = ""), "\n")
  e2e_click_testid(driver, "trx-norm-run", timeout = timeout)
  e2e_wait_for_step_status(driver, "transcriptomics", "normalization", "complete", timeout = 600000L)
}

test_that("UXC proteomics DIA: result views keep what was tested when the comparisons change", {
  .uxc_journey("proteomics", "prot_dia")
})
test_that("UXC lipidomics: result views keep what was tested when the comparisons change", {
  .uxc_journey("lipidomics", "lipid_canonical")
})
test_that("UXC metabolomics: result views keep what was tested when the comparisons change", {
  .uxc_journey("metabolomics", "metab_lc")
})
test_that("UXC transcriptomics: result views keep what was tested when the comparisons change", {
  .uxc_journey("transcriptomics", "trx_screen")
})
