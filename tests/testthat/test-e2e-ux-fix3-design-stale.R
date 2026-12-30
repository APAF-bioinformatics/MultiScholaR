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

# The import with the given folder, the questions it asks answered.
.uxs_import <- function(app, folder) {
  .uxp_design_tab(app)
  e2e_click_input_id(app$driver, e2e_input_id(app$omic, "design", "show_import_modal"), timeout = 120000L)
  dir_input <- e2e_input_id(app$omic, "design",
    if (identical(app$omic, "proteomics")) "import_dir_text" else "import_dir")
  e2e_wait_for_input_id(app$driver, dir_input, timeout = 120000L)
  e2e_set_input_and_idle(app$driver, dir_input, folder, timeout = 60000L)
  .uxs_listen(app)
  e2e_click_input_id(app$driver, e2e_input_id(app$omic, "design", "confirm_import"), timeout = 120000L)
  e2e_wait_for_idle(app$driver, timeout = 180000L)
  for (question in c("foreign_design_confirm", "confirm_design_resave")) {
    e2e_click_optional_input_id(app$driver, e2e_input_id(app$omic, "design", question), timeout = 10000L)
    e2e_wait_for_idle(app$driver, timeout = 180000L)
  }
  Sys.sleep(5)
  cat("UXS", app$label, "after the import said:", substr(.uxs_heard(app), 1L, 900L), "\n")
}

.uxs_save <- function(app) {
  .uxs_listen(app)
  .uxp_click(app, "save_results")
  e2e_wait_for_idle(app$driver, timeout = 180000L)
  e2e_click_optional_input_id(app$driver, e2e_input_id(app$omic, "design", "confirm_design_resave"), timeout = 10000L)
  e2e_wait_for_idle(app$driver, timeout = 180000L)
  Sys.sleep(5)
  cat("UXS", app$label, "after Save said:", substr(.uxs_heard(app), 1L, 900L), "\n")
}

# `own`: the project's own folder with its comparisons file edited outside the app. `design-only`: a folder of the design
# file and the comparisons file alone.
.uxs_journey <- function(app, qc, kind = "own") {
  before <- .uxs_saved(app)
  cat("UXS", app$label, "saved first:", before, "\n")
  qc()
  e2e_wait_for_idle(app$driver, timeout = 240000L)
  folder <- app$source_dir
  if (identical(kind, "design-only")) {
    folder <- file.path(tempdir(), paste0("uxs-given-", app$label))
    dir.create(folder)
    file.copy(file.path(app$source_dir, "design_matrix.tab"), folder)
  }
  writeLines(.uxs_reverse(before[[1L]]), file.path(folder, "contrast_strings.tab"))
  .uxs_import(app, folder)
  imported <- .uxs_saved(app)
  shown <- .uxs_lines(app)
  cat("UXS", app$label, "project file after the import:", imported, "\n")
  cat("UXS", app$label, "page lists after the import:", shown, "\n")
  .uxs_save(app)
  written <- .uxs_saved(app)
  listed <- .uxs_lines(app)
  cat("UXS", app$label, "project file after Save:", written, "\n")
  cat("UXS", app$label, "page lists after Save:", listed, "\n")
  expect_identical(.uxs_bare(imported), .uxs_reverse(before[[1L]]))
  expect_identical(.uxs_bare(shown), .uxs_bare(imported))
  expect_identical(.uxs_bare(written), .uxs_bare(imported))
  expect_identical(.uxs_bare(listed), .uxs_bare(imported))
}

# The project's own folder with only the model formula changed, after Quality Control.
.uxs_formula_journey <- function(app, qc) {
  qc()
  e2e_wait_for_idle(app$driver, timeout = 240000L)
  config <- file.path(app$source_dir, "config.ini")
  wanted <- "~ 0 + group + replicates"
  lines <- readLines(config)
  lines[grepl("^formula_string", lines)] <- paste("formula_string =", wanted)
  writeLines(lines, config)
  formula_in_file <- function() trimws(sub("^formula_string *=", "", grep("^formula_string", readLines(config), value = TRUE)))
  box <- function() {
    .uxp_design_tab(app)
    app$driver$get_js(sprintf("(document.getElementById(%s)||{}).value",
      jsonlite::toJSON(.uxp_id(app, "formula_string"), auto_unbox = TRUE)))
  }
  .uxs_import(app, app$source_dir)
  shown <- box()
  cat("UXS", app$label, "formula box after the import:", shown, "file:", formula_in_file(), "\n")
  .uxs_save(app)
  cat("UXS", app$label, "formula box after Save:", box(), "file:", formula_in_file(), "\n")
  expect_identical(gsub(" ", "", shown), gsub(" ", "", wanted))
  expect_identical(gsub(" ", "", formula_in_file()), gsub(" ", "", wanted))
}

.uxs_lane <- function(lane_id, omic, qc, journey = .uxs_journey) {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[[lane_id]]
  root <- tempfile(paste0("uxs-", lane_id, "-"))
  dir.create(root)
  app <- .uxo_start(paste0("UXS-", lane_id, "-", basename(root)), omic, root)
  e2e_with_failure_artifacts(app$driver, app$label, {
    e2e_upload_lane_inputs(app$driver, lane)
    e2e_click_process_import(app$driver, omic)
    e2e_wait_for_step_status(app$driver, omic, "setup_import", "complete", timeout = 180000L)
    .uxp_first_design(app, lane)
    journey(app, function() qc(app$driver))
  })
}

.uxs_lipid_qc <- function(driver) {
  e2e_run_lipid_qc_finalize(driver, timeout = 240000L)
  e2e_wait_for_step_status(driver, "lipidomics", "quality_control", "complete", timeout = 240000L)
}
.uxs_metab_qc <- function(driver) {
  e2e_run_metab_qc_finalize(driver, timeout = 240000L)
  e2e_wait_for_step_status(driver, "metabolomics", "quality_control", "complete", timeout = 240000L)
}
.uxs_prot_qc <- function(driver) {
  e2e_run_prot_protein_qc(driver, timeout = 180000L)
  e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 180000L)
}

.uxs_rna <- function(kind) {
  skip_if_no_e2e_browser()
  skipWithoutTrxDeclReference()
  reference <- trxDeclReference("trx_edge_12")
  design <- utils::read.delim(file.path(reference$dir, "design_matrix.tab"), stringsAsFactors = FALSE)
  root <- tempfile("uxs-trx-")
  dir.create(root)
  app <- .uxo_start(paste0("UXS-rna-", basename(root)), "transcriptomics", root)
  e2e_with_failure_artifacts(app$driver, app$label, {
    .e2e_trx_import(app$driver, file.path(reference$dir, "counts.tsv"), 300000L)
    e2e_wait_for_step_status(app$driver, "transcriptomics", "setup_import", "complete", timeout = 300000L)
    .e2e_trx_design(app$driver, design, 300000L)
    e2e_wait_for_step_status(app$driver, "transcriptomics", "design_matrix", "complete", timeout = 300000L)
    .uxs_journey(app, function() {
      .e2e_trx_qc(app$driver, 300000L)
      e2e_wait_for_step_status(app$driver, "transcriptomics", "quality_control", "complete", timeout = 300000L)
    }, kind)
  })
}

test_that("UXS lipidomics: imported comparisons are what the Design page shows and saves", {
  .uxs_lane("lipid_canonical", "lipidomics", .uxs_lipid_qc)
})
test_that("UXS metabolomics: imported comparisons are what the Design page shows and saves", {
  .uxs_lane("metab_lc", "metabolomics", .uxs_metab_qc)
})
test_that("UXS proteomics: imported comparisons are what the Design page shows and saves", {
  .uxs_lane("prot_lfq", "proteomics", .uxs_prot_qc)
})
test_that("UXS RNA: imported comparisons are what the Design page shows and saves", {
  .uxs_rna("own")
})

.uxs_design_only <- function(app, qc) .uxs_journey(app, qc, "design-only")
test_that("UXS lipidomics, design file only: imported comparisons are shown and saved", {
  .uxs_lane("lipid_canonical", "lipidomics", .uxs_lipid_qc, .uxs_design_only)
})
test_that("UXS metabolomics, design file only: imported comparisons are shown and saved", {
  .uxs_lane("metab_lc", "metabolomics", .uxs_metab_qc, .uxs_design_only)
})
test_that("UXS proteomics, design file only: imported comparisons are shown and saved", {
  .uxs_lane("prot_lfq", "proteomics", .uxs_prot_qc, .uxs_design_only)
})
test_that("UXS RNA, design file only: imported comparisons are shown and saved", {
  .uxs_rna("design-only")
})

test_that("UXS lipidomics: an imported formula is what the Design page shows and saves", {
  .uxs_lane("lipid_canonical", "lipidomics", .uxs_lipid_qc, .uxs_formula_journey)
})

# The project folder cannot be written while another folder is imported: the page lists the imported comparisons and
# says the design files were not updated; once the folder can be written, Save Design writes them and the notice goes.
.uxs_unwritable_journey <- function(app, qc, kind = "full") {
  skip_on_os("windows")
  before <- .uxs_saved(app)
  qc()
  e2e_wait_for_idle(app$driver, timeout = 240000L)
  folder <- file.path(tempdir(), paste0("uxs-locked-", app$label))
  dir.create(folder)
  files <- if (identical(kind, "full")) list.files(app$source_dir, full.names = TRUE) else
    file.path(app$source_dir, "design_matrix.tab")
  file.copy(files[!dir.exists(files)], folder)
  writeLines(.uxs_reverse(before[[1L]]), file.path(folder, "contrast_strings.tab"))
  notice <- function() {
    .uxp_design_tab(app)
    grepl("The design files were not updated", app$driver$get_js("document.body.innerText"), fixed = TRUE)
  }
  mode <- file.mode(app$source_dir)
  Sys.chmod(app$source_dir, "0500")
  on.exit(Sys.chmod(app$source_dir, mode), add = TRUE)
  .uxs_import(app, folder)
  shown <- .uxs_lines(app)
  cat("UXS", app$label, "locked folder, page lists:", shown, "file:", .uxs_saved(app), "\n")
  expect_identical(.uxs_bare(shown), .uxs_reverse(before[[1L]]))
  expect_identical(.uxs_saved(app), before)
  expect_true(notice())
  Sys.chmod(app$source_dir, mode)
  .uxs_save(app)
  cat("UXS", app$label, "after Save, file:", .uxs_saved(app), "\n")
  expect_identical(.uxs_bare(.uxs_saved(app)), .uxs_reverse(before[[1L]]))
  expect_false(notice())
}

test_that("UXS lipidomics, project folder locked: the page lists the comparisons and says the files are behind", {
  .uxs_lane("lipid_canonical", "lipidomics", .uxs_lipid_qc, .uxs_unwritable_journey)
})
test_that("UXS proteomics, project folder locked: the page lists the comparisons and says the files are behind", {
  .uxs_lane("prot_lfq", "proteomics", .uxs_prot_qc, .uxs_unwritable_journey)
})
test_that("UXS metabolomics, design file only, project folder locked: the same", {
  .uxs_lane("metab_lc", "metabolomics", .uxs_metab_qc, function(app, qc) .uxs_unwritable_journey(app, qc, "design-only"))
})
