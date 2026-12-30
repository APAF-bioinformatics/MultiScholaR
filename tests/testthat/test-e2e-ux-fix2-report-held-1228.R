# The installed-app fault 7 journey: a second report while the first one cannot be written.

source(testthat::test_path("uxn-newdata-body.R"), local = TRUE)

test_that("E2E lipidomics: Generate Report over a report that cannot be written says so and leaves it whole", {
  skip_if_no_e2e_browser()
  omic <- "lipidomics"
  family <- .uxn_wide(omic)
  label <- "UXH-held"
  root <- file.path(tempdir(), paste0("E2E-", label, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  paths <- family$paths(root, label)
  driver <- .uxn_start(omic, label, root)
  text_of <- function(selector) as.character(driver$get_js(sprintf(
    "Array.from(document.querySelectorAll(%s)).map(function(e){return e.innerText;}).join('\\n')",
    jsonlite::toJSON(selector, auto_unbox = TRUE))))
  click <- function(testid) {
    e2e_click_testid(driver, testid, timeout = 300000L)
    Sys.sleep(3)
    e2e_wait_for_idle(driver, timeout = 600000L)
    Sys.sleep(2)
  }
  tryCatch(e2e_with_failure_artifacts(driver, label, {
    family$analyse(driver, family$seed, paths)
    e2e_switch_workflow_tab(driver, omic, "summary", timeout = 300000L)
    e2e_set_input_and_idle(driver, e2e_input_id(omic, "summary", "experiment_label"), label, timeout = 60000L)
    click("lipid-summary-save-args")
    click("lipid-summary-copy-publication")
    click("lipid-summary-generate-report")
    report <- list.files(root, "^lipidomics_report_lipidomics_.*[.]docx$", recursive = TRUE, full.names = TRUE)
    expect_length(report, 1L)
    before <- unname(tools::md5sum(report))
    Sys.chmod(report, "0444")
    on.exit(Sys.chmod(report, "0644"), add = TRUE)
    click("lipid-summary-generate-report")
    notices <- text_of("#shiny-notification-panel")
    message("---- notices: ", notices)
    expect_match(notices, "could not be written. It is probably open in another program", fixed = TRUE)
    # The page says it without a click, in the line beside the buttons.
    said <- text_of("[id$='summary-bar_status']")
    message("---- status line: ", said)
    expect_match(said, "The report was not made", fixed = TRUE)
    expect_match(said, "Download Report gives the earlier report.", fixed = TRUE)
    # The session summary is under "Details", closed until it is clicked.
    driver$run_js(paste0("document.querySelectorAll(\"[id$='session_summary']\").forEach(function(e){",
      "var d = e.closest('details'); if (d && !d.open) d.querySelector('summary').click(); });"))
    e2e_wait_for_idle(driver, timeout = 60000L)
    summary <- text_of("[id$='session_summary']")
    message("---- session summary: ", summary)
    expect_match(summary, "New report not made", fixed = TRUE)
    expect_match(summary, "is still there", fixed = TRUE)
    expect_identical(unname(tools::md5sum(report)), before)
    template <- text_of("[id$='template_status']")
    message("---- template: ", template)
    expect_false(grepl("not in your project yet", template, fixed = TRUE))
    Sys.chmod(report, "0644")
    click("lipid-summary-generate-report")
    expect_match(text_of("[id$='session_summary']"), "Report generated", fixed = TRUE)
  }), finally = e2e_stop_driver(driver))
})
