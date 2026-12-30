library(testthat)

# In the running app: after Quality Control, a design folder that differs from the saved design only in its comparisons
# is imported. The Design page lists the imported comparisons, and Save Design writes what the page lists. Lines starting
# `UXS` are what the run found.

# The lane helpers of the own-folder journeys (its assignments only, not its tests).
for (expression in parse(testthat::test_path("test-e2e-ux-fix2-design-own-folder.R"))) {
  if (is.call(expression) && identical(expression[[1L]], as.name("<-"))) eval(expression)
}

.uxs_lines <- function(app) {
  .uxp_design_tab(app)
  .uxp_set(app, "main_tabs", "Contrasts")
  Sys.sleep(3)
  unlist(app$driver$get_js(sprintf(
    "Array.from(document.querySelectorAll('#%s code')).map(function(e){return e.innerText.trim();})",
    .uxp_id(app, "defined_contrasts_display"))))
}

.uxs_saved <- function(app) readLines(file.path(app$source_dir, "contrast_strings.tab"))

# The file holds `groupA-groupB`; the page lists `A_vs_B=groupA-groupB`.
.uxs_reverse <- function(line) paste(rev(strsplit(sub("^.*=", "", line), "-", fixed = TRUE)[[1L]]), collapse = "-")
.uxs_bare <- function(lines) sub("^.*=", "", lines)

# Every notification's text is kept, also one that has closed since.
.uxs_listen <- function(app) app$driver$get_js(paste0("window.__seen=[]; new MutationObserver(function(){",
  "document.querySelectorAll('.shiny-notification-content-text').forEach(function(e){var t=e.innerText.trim(); ",
  "if(t && window.__seen.indexOf(t)<0) window.__seen.push(t);});}).observe(document.body,",
  "{childList:true,subtree:true,characterData:true}); true"))
.uxs_heard <- function(app) gsub("[[:space:]]+", " ", paste(unlist(app$driver$get_js("window.__seen")), collapse = " | "))

.uxs_journey <- function(app, qc) {
  before <- .uxs_saved(app)
  cat("UXS", app$label, "saved first:", before, "\n")
  qc()
  e2e_wait_for_idle(app$driver, timeout = 240000L)
  folder <- file.path(tempdir(), paste0("uxs-given-", app$label))
  dir.create(folder)
  file.copy(list.files(app$source_dir, full.names = TRUE), folder)
  writeLines(.uxs_reverse(before[[1L]]), file.path(folder, "contrast_strings.tab"))
  .uxp_design_tab(app)
  e2e_click_input_id(app$driver, e2e_input_id(app$omic, "design", "show_import_modal"), timeout = 120000L)
  dir_input <- e2e_input_id(app$omic, "design",
    if (identical(app$omic, "proteomics")) "import_dir_text" else "import_dir")
  e2e_wait_for_input_id(app$driver, dir_input, timeout = 120000L)
  e2e_set_input_and_idle(app$driver, dir_input, folder, timeout = 60000L)
  .uxs_listen(app)
  e2e_click_input_id(app$driver, e2e_input_id(app$omic, "design", "confirm_import"), timeout = 120000L)
  e2e_wait_for_idle(app$driver, timeout = 180000L)
  Sys.sleep(5)
  cat("UXS", app$label, "after the import said:", substr(.uxs_heard(app), 1L, 900L), "\n")
  imported <- .uxs_saved(app)
  shown <- .uxs_lines(app)
  cat("UXS", app$label, "project file after the import:", imported, "\n")
  cat("UXS", app$label, "page lists after the import:", shown, "\n")
  .uxs_listen(app)
  .uxp_click(app, "save_results")
  e2e_wait_for_idle(app$driver, timeout = 180000L)
  Sys.sleep(5)
  cat("UXS", app$label, "after Save said:", substr(.uxs_heard(app), 1L, 900L), "\n")
  written <- .uxs_saved(app)
  listed <- .uxs_lines(app)
  cat("UXS", app$label, "project file after Save:", written, "\n")
  cat("UXS", app$label, "page lists after Save:", listed, "\n")
  expect_length(imported, 1L)
  expect_false(identical(imported, before))
  expect_identical(.uxs_bare(imported), .uxs_reverse(before[[1L]]))
  expect_identical(.uxs_bare(shown), .uxs_bare(imported))
  expect_identical(.uxs_bare(written), .uxs_bare(imported))
  expect_identical(.uxs_bare(listed), .uxs_bare(imported))
}

.uxs_lane <- function(lane_id, omic, qc) {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[[lane_id]]
  root <- file.path(tempdir(), paste0("uxs-", lane_id, "-", Sys.getpid()))
  dir.create(root)
  app <- .uxo_start(paste0("UXS-", lane_id), omic, root)
  e2e_with_failure_artifacts(app$driver, app$label, {
    e2e_upload_lane_inputs(app$driver, lane)
    e2e_click_process_import(app$driver, omic)
    e2e_wait_for_step_status(app$driver, omic, "setup_import", "complete", timeout = 180000L)
    .uxp_first_design(app, lane)
    .uxs_journey(app, function() qc(app$driver))
  })
}

test_that("UXS lipidomics: imported comparisons are what the Design page shows and saves", {
  .uxs_lane("lipid_canonical", "lipidomics", function(driver) {
    e2e_run_lipid_qc_finalize(driver, timeout = 240000L)
    e2e_wait_for_step_status(driver, "lipidomics", "quality_control", "complete", timeout = 240000L)
  })
})

test_that("UXS metabolomics: imported comparisons are what the Design page shows and saves", {
  .uxs_lane("metab_lc", "metabolomics", function(driver) {
    e2e_run_metab_qc_finalize(driver, timeout = 240000L)
    e2e_wait_for_step_status(driver, "metabolomics", "quality_control", "complete", timeout = 240000L)
  })
})

test_that("UXS proteomics: imported comparisons are what the Design page shows and saves", {
  .uxs_lane("prot_lfq", "proteomics", function(driver) {
    e2e_run_prot_protein_qc(driver, timeout = 180000L)
    e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 180000L)
  })
})

test_that("UXS RNA: imported comparisons are what the Design page shows and saves", {
  skip_if_no_e2e_browser()
  skipWithoutTrxDeclReference()
  reference <- trxDeclReference("trx_edge_12")
  design <- utils::read.delim(file.path(reference$dir, "design_matrix.tab"), stringsAsFactors = FALSE)
  root <- file.path(tempdir(), paste0("uxs-trx-", Sys.getpid()))
  dir.create(root)
  app <- .uxo_start("UXS-rna", "transcriptomics", root)
  e2e_with_failure_artifacts(app$driver, app$label, {
    .e2e_trx_import(app$driver, file.path(reference$dir, "counts.tsv"), 300000L)
    e2e_wait_for_step_status(app$driver, "transcriptomics", "setup_import", "complete", timeout = 300000L)
    .e2e_trx_design(app$driver, design, 300000L)
    e2e_wait_for_step_status(app$driver, "transcriptomics", "design_matrix", "complete", timeout = 300000L)
    .uxs_journey(app, function() {
      .e2e_trx_qc(app$driver, 300000L)
      e2e_wait_for_step_status(app$driver, "transcriptomics", "quality_control", "complete", timeout = 300000L)
    })
  })
})
