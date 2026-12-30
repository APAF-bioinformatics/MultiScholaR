library(testthat)

# In the running app (lipidomics, MaxQuant LFQ): a sample with no batch stops the analysis with a sentence naming it; and
# a reopened session whose formula differs from the project's config.ini, with nothing recorded to decide, shows both and
# takes the one the user picks, then does not ask again (lipids and proteins). Lines starting `UXM` are what the run found.

# The project, design, QC and tab helpers of the model-formula app test.
for (.uxd_call in parse(testthat::test_path("test-e2e-ux-fix-model.R"))) {
  if (is.call(.uxd_call) && identical(.uxd_call[[1L]], as.name("<-"))) eval(.uxd_call)
}

# What the differential analysis page shows: the Run button, the reason under it, the status and the card.
.uxd_da_page <- function(app) {
  ids <- vapply(c(button = "run_da_analysis", why = "run_da_analysis_why", status = "da_status", card = "da_card"),
    function(x) e2e_input_id(app$omic, "da", x), character(1))
  app$driver$get_js(sprintf(paste0("(function(ids){var o={};for(var k in ids){var e=document.getElementById(ids[k]);",
    "o[k]=!e?null:k==='button'?!!e.disabled:(e.innerText||e.textContent).replace(/\\s+/g,' ').trim();}",
    "return JSON.stringify(o);})(%s)"), jsonlite::toJSON(as.list(ids), auto_unbox = TRUE)))
}

.uxd_refused_before_run <- function(app, missing) {
  run <- e2e_input_id(app$omic, "da", "run_da_analysis")
  reason <- sprintf("design has no value in 'batch' for %s,", missing)
  app$driver$get_js("document.querySelectorAll('.shiny-notification').forEach(function(e){e.remove();}); true")
  e2e_wait_for_idle(app$driver, timeout = 240000L)
  Sys.sleep(5)
  shown <- .uxd_da_page(app)
  cat("UXM", app$omic, "with a sample that has no batch:", shown, "\n")
  page <- jsonlite::fromJSON(shown)
  expect_true(page$button)
  expect_match(page$why, "Run differential abundance is off.", fixed = TRUE)
  expect_match(page$why, paste("The", reason), fixed = TRUE)
  expect_no_match(page$why, "was not run", fixed = TRUE)
  expect_no_match(page$status, "was not run", fixed = TRUE)
  expect_length(gregexpr(reason, page$why, fixed = TRUE)[[1L]], 1L)
  expect_match(page$why, "Give these samples a value on the Design page, or take the column out of the formula.",
    fixed = TRUE)
  expect_match(page$status, "^(Not ready|\\[NOT READY\\])")
  expect_no_match(page$status, "[READY]", fixed = TRUE)
  expect_no_match(page$status, "Ready. Press", fixed = TRUE)
  # A press sent past the greyed button: the run itself refuses, and nothing is written.
  app$driver$get_js(sprintf("Shiny.setInputValue(%s, 99, {priority:'event'}); true", jsonlite::toJSON(run, auto_unbox = TRUE)))
  Sys.sleep(30)
  e2e_wait_for_idle(app$driver, timeout = 240000L)
  expect_match(jsonlite::fromJSON(.uxd_da_page(app))$card, reason, fixed = TRUE)
  expect_length(list.files(app$paths$da_output_dir, recursive = TRUE), 0L)
}

.uxd_lane <- function(lane_id, omic, pooled = FALSE) {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[[lane_id]]
  run_id <- paste0(lane_id, if (pooled) "-pooled") # a project name of its own in the one process
  saved <- file.path(tempdir(), paste0("uxd-saved-", run_id, "-", Sys.getpid()))
  # The Design page refuses a batch entered for some samples only, so the gap comes from a saved folder's design file.
  first <- .uxm_start(paste0("UXD-", run_id), omic)
  first$lane_id <- lane_id
  e2e_with_failure_artifacts(first$driver, first$label, {
    if (identical(omic, "proteomics")) guiEntryInstallUniprotCache(first$paths)
    e2e_upload_lane_inputs(first$driver, lane)
    e2e_click_process_import(first$driver, omic)
    e2e_wait_for_step_status(first$driver, omic, "setup_import", "complete", timeout = 180000L)
    .uxm_design(first, lane)
    dir.create(saved)
    file.copy(list.files(first$paths$source_dir, pattern = "^(design_matrix|contrast_strings|data_cln.*|assay_manifest|column_mapping|manifest|config)\\.(tab|txt|json|ini)$",
      full.names = TRUE), saved)
  })
  e2e_stop_driver(first$driver)
  design <- utils::read.delim(file.path(saved, "design_matrix.tab"), colClasses = "character", check.names = FALSE)
  missing <- design$Run[[1L]]
  design$batch[[1L]] <- ""
  if (pooled) {
    design$sample_role <- "sample"
    design$sample_role[[1L]] <- "pooled"
  }
  utils::write.table(design, file.path(saved, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE)

  app <- .uxm_start(paste0("UXDB-", run_id), omic)
  app$lane_id <- lane_id
  e2e_with_failure_artifacts(app$driver, app$label, {
    if (identical(omic, "proteomics")) guiEntryInstallUniprotCache(app$paths)
    .uxm_tab(app, "design")
    e2e_click_input_id(app$driver, e2e_input_id(omic, "design", "show_import_modal"), timeout = 120000L)
    e2e_set_input_and_idle(app$driver, e2e_input_id(omic, "design",
      if (identical(omic, "proteomics")) "import_dir_text" else "import_dir"), saved, timeout = 60000L)
    e2e_click_input_id(app$driver, e2e_input_id(omic, "design", "confirm_import"), timeout = 120000L)
    e2e_wait_for_idle(app$driver, timeout = 120000L)
    e2e_wait_for_step_status(app$driver, omic, "design_matrix", "complete", timeout = 180000L)
    .uxm_qc_norm(app)
    da <- function(input) e2e_input_id(omic, "da", input)
    said <- function(text) e2e_wait_for_js(app$driver, sprintf(
      "Array.from(document.querySelectorAll('.shiny-notification, .modal-content')).some(function(n){return (n.textContent||'').indexOf(%s)!==-1;})",
      jsonlite::toJSON(text, auto_unbox = TRUE)), timeout = 240000L)

    .uxm_tab(app, "da")
    e2e_click_da_load_session(app$driver, omic)
    e2e_wait_for_idle(app$driver, timeout = 240000L)
    if (pooled) {
      # The run leaves a pooled sample out, so it needs no batch: Run is on and the analysis finishes.
      Sys.sleep(5)
      shown <- .uxd_da_page(app)
      cat("UXM", omic, "with a pooled sample that has no batch:", shown, "\n")
      expect_false(jsonlite::fromJSON(shown)$button)
      e2e_click_da_run(app$driver, omic, timeout = 60000L)
      e2e_wait_for_js(app$driver, sprintf(
        "(document.getElementById(%s)||{textContent:''}).textContent.indexOf('Differential abundance finished') !== -1",
        jsonlite::toJSON(da("da_card"), auto_unbox = TRUE)), timeout = 240000L)
      expect_gt(length(list.files(app$paths$da_output_dir, recursive = TRUE)), 0L)
      return(invisible(NULL))
    }
    # The page says it before the press: Run is off, and a press sent past it writes nothing.
    .uxd_refused_before_run(app, missing)
    if (identical(omic, "metabolomics")) return(invisible(NULL))

    # The project's config.ini now holds another formula and no time: nothing recorded says which is newer.
    config <- file.path(app$paths$source_dir, "config.ini")
    lines <- grep("^; formula saved:", readLines(config), value = TRUE, invert = TRUE)
    writeLines(sub("^\\s*formula_string\\s*=.*", "formula_string = ~ 0 + group", lines), config)
    load_again <- function() e2e_click_da_load_session(app$driver, omic)
    if (identical(omic, "lipidomics")) {
      # Lipidomics loads the session's files, so it asks once: replace this project's files? No changes nothing; yes sets
      # the edited config.ini aside and uses the session's formula.
      edited <- unname(tools::md5sum(config))
      aside <- function() list.files(file.path(app$paths$source_dir), "^config[.]ini$", recursive = TRUE, full.names = TRUE)
      aside_before <- grep("replaced_by_session_load", aside(), value = TRUE)
      question <- function() {
        app$driver$get_js("document.querySelectorAll('.shiny-notification').forEach(function(e){e.remove();}); true")
        load_again()
        e2e_wait_for_js(app$driver, "document.querySelector('[id$=confirm_replace_session]') !== null", timeout = 240000L)
        Sys.sleep(2)
        app$driver$get_js("document.querySelector('[id$=confirm_replace_session]').closest('.modal-content').textContent")
      }
      asked <- question()
      cat("UXM", omic, "the replacement question:", gsub("\\s+", " ", asked), "\n")
      app$driver$get_js(paste0("document.querySelector('.modal-footer [data-dismiss=modal], ",
        ".modal-footer [data-bs-dismiss=modal]').click(); true"))
      Sys.sleep(3)
      e2e_wait_for_idle(app$driver, timeout = 240000L)
      expect_identical(unname(tools::md5sum(config)), edited)
      expect_identical(grep("replaced_by_session_load", aside(), value = TRUE), aside_before)
      question()
      app$driver$get_js("document.querySelector('[id$=confirm_replace_session]').click(); true")
      said("loaded.")
      e2e_wait_for_idle(app$driver, timeout = 240000L)
      kept <- setdiff(grep("replaced_by_session_load", aside(), value = TRUE), aside_before)
      expect_length(kept, 1L)
      expect_identical(unname(tools::md5sum(kept)), edited)
      expect_identical(.uxm_box(app), "~ 0 + group + batch")
      told <- paste(.uxm_said(app, "after the answer yes"), collapse = " ")
      .uxd_refused_before_run(app, missing)
      # What is not yet so is asserted last, after everything that is.
      expect_match(asked, "Replace this project's files?", fixed = TRUE)
      expect_match(asked, "This project holds files or work that differ from the session saved", fixed = TRUE)
      expect_match(asked, "into a folder named replaced_by_session_load in", fixed = TRUE)
      expect_match(told, "1 file was moved aside into", fixed = TRUE)
      expect_match(told, "Next: (press 'Run differential abundance'|open 'Summary and report')")
    } else {
    load_again()
    said("Which model formula?")
    text <- .uxm_said(app, "the question")
    expect_match(paste(text), "Saved session: ~ 0 + group + batch", fixed = TRUE)
    expect_match(paste(text), "Project configuration: ~ 0 + group", fixed = TRUE)
    e2e_click_input_id(app$driver, da("formula_from_project"), timeout = 60000L)
    e2e_wait_for_idle(app$driver, timeout = 120000L)
    cat("UXM", omic, "box after choosing the project's formula:", .uxm_box(app), "\n")
    expect_identical(.uxm_box(app), "~ 0 + group")
    expect_length(grep("^; formula saved:", readLines(config)), 1L)
    load_again()
    e2e_wait_for_idle(app$driver, timeout = 240000L)
    expect_false(isTRUE(app$driver$get_js("document.querySelector('.modal.show, .modal.in') !== null")))
    expect_identical(.uxm_box(app), "~ 0 + group")
    }
  })
  e2e_stop_driver(app$driver)
}

test_that("UXD lipidomics: a missing batch stops the analysis; two formulas and no time ask", {
  .uxd_lane("lipid_canonical", "lipidomics")
})

test_that("UXD metabolomics: a missing batch stops the analysis", {
  .uxd_lane("metab_lc", "metabolomics")
})

test_that("UXD metabolomics: a pooled sample without batch does not stop the analysis", {
  .uxd_lane("metab_lc", "metabolomics", pooled = TRUE)
})

test_that("UXD MaxQuant LFQ: a missing batch stops the analysis; two formulas and no time ask", {
  .uxd_lane("prot_lfq", "proteomics")
})
