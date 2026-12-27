library(testthat)

# Lipidomics, metabolomics and transcriptomics in the real app: analyse, save another list of comparisons, analyse,
# Copy, close; open the project again in a new process and load its own session. The list and the tables are those
# last saved and analysed.

source(testthat::test_path("uxn-newdata-body.R"), local = TRUE)

.uxm_change <- function(omic, family, tag, prefix) {
  skip_if_no_e2e_browser()
  timeout <- 300000L
  label <- paste0("UXM-", tag)
  root <- file.path(tempdir(), paste0("E2E-", label, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  paths <- family$paths(root, label)
  builder <- function(x) e2e_input_id(omic, "design", paste0("builder-", x))
  list_of <- function(driver) {
    e2e_switch_workflow_tab(driver, omic, "design", timeout = timeout)
    Sys.sleep(3)
    e2e_wait_for_idle(driver, timeout = timeout)
    shown <- as.character(driver$get_js(sprintf("var e=document.getElementById(%s); e ? e.textContent.trim() : ''",
      jsonlite::toJSON(builder("defined_contrasts_display"), auto_unbox = TRUE))))
    message(sprintf("---- %s design page list: %s", label, shown))
    shown
  }
  file_list <- function() {
    file <- file.path(paths$source_dir, "contrast_strings.tab")
    value <- if (file.exists(file)) readLines(file, warn = FALSE) else "(no file)"
    message(sprintf("---- %s contrast_strings.tab: %s", label, paste(value, collapse = " ; ")))
    value
  }
  run_da <- function(driver) {
    e2e_switch_workflow_tab(driver, omic, "de", timeout = timeout)
    e2e_click_testid(driver, paste0(prefix, "-da-run"), timeout = timeout)
    Sys.sleep(3)
    e2e_wait_for_step_status(driver, omic, "differential_analysis", "complete", timeout = 600000L)
    e2e_wait_for_idle(driver, timeout = 600000L)
  }
  made <- new.env()
  first <- .uxn_start(omic, label, root)
  tryCatch(e2e_with_failure_artifacts(first, label, {
    family$analyse(first, family$seed, paths)
    listed <- file_list()
    e2e_switch_workflow_tab(first, omic, "design", timeout = timeout)
    e2e_set_input_and_idle(first, builder("main_tabs"), "Contrasts", timeout = timeout)
    pair <- regmatches(listed[[1L]], gregexpr("group[A-Za-z0-9.]+", listed[[1L]]))[[1L]]
    pair <- utils::tail(sub("^group", "", pair), 2L)
    for (i in 1:6) {
      first$get_js(sprintf("var e=document.getElementById(%s); var b=e&&e.querySelector('button'); if(b) b.click(); true",
        jsonlite::toJSON(builder("defined_contrasts_display"), auto_unbox = TRUE)))
      e2e_wait_for_idle(first, timeout = timeout)
    }
    # the other direction of the first comparison
    choices <- e2e_selectize_option_values(first, builder("contrast_group1"), timeout = timeout)
    for (i in 1:2) e2e_set_selectize_values(first, builder(paste0("contrast_group", i)),
      e2e_match_available_values(rev(pair)[[i]], choices), timeout = timeout, multiple = FALSE)
    e2e_click_input_id(first, builder("add_contrast"), timeout = timeout)
    e2e_wait_for_idle(first, timeout = timeout)
    e2e_click_input_id(first, builder("save_results"), timeout = timeout)
    e2e_wait_for_idle(first, timeout = 600000L)
    e2e_click_optional_input_id(first, e2e_input_id(omic, "design", "confirm_design_resave"), timeout = 30000L)
    e2e_wait_for_idle(first, timeout = 600000L)
    run_da(first)
    made$listed <- file_list()
    expect_false(identical(made$listed, listed))
    made$page <- list_of(first)
    made$tables <- .uxn_tables(paths)
    e2e_switch_workflow_tab(first, omic, "summary", timeout = timeout)
    .uxn_watch(first)
    e2e_click_testid(first, paste0(prefix, "-summary-copy-publication"), timeout = timeout)
    e2e_wait_for_idle(first, timeout = 600000L)
    message(sprintf("---- %s copy said: %s", label, paste(unlist(first$get_js("window.__seen")), collapse = " | ")))
  }), finally = e2e_stop_driver(first))

  again <- .uxn_start(omic, label, root, reopen = TRUE)
  tryCatch(e2e_with_failure_artifacts(again, paste0(label, "-again"), {
    e2e_switch_workflow_tab(again, omic, "de", timeout = timeout)
    .uxn_watch(again)
    e2e_click_testid(again, paste0(prefix, "-da-load-session"), timeout = timeout)
    until <- Sys.time() + 420
    said <- ""
    while (!grepl("loaded[.]|not loaded|not opened|Error|could not|No exported|not found", said) && Sys.time() < until) {
      Sys.sleep(2)
      for (confirm in c("confirm_load_session", "confirm_replace_session")) again$get_js(sprintf(
        "var b=document.getElementById(%s); if (b) b.click(); true",
        jsonlite::toJSON(e2e_input_id(omic, "da", confirm), auto_unbox = TRUE)))
      said <- paste(unlist(again$get_js("window.__seen")), collapse = " | ")
    }
    e2e_wait_for_idle(again, timeout = 600000L)
    message(sprintf("---- %s load said: %s", label, said))
    expect_match(said, "loaded[.]")
    page <- list_of(again)
    expect_identical(page, made$page)
    file_list()
    run_da(again)
    expect_identical(file_list(), made$listed)
    expect_identical(.uxn_tables(paths), made$tables)
  }), finally = e2e_stop_driver(again))
}

test_that("E2E lipidomics: own session after Copy and reopen holds the comparisons saved since", {
  .uxm_change("lipidomics", .uxn_wide("lipidomics"), "lipid", "lipid")
})
test_that("E2E metabolomics: own session after Copy and reopen holds the comparisons saved since", {
  .uxm_change("metabolomics", .uxn_wide("metabolomics"), "metab", "metab")
})
test_that("E2E transcriptomics: own session after Copy and reopen holds the comparisons saved since", {
  .uxm_change("transcriptomics", .uxn_rna(), "rna", "trx")
})
