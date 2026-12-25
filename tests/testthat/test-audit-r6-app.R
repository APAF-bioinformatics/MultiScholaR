# Audit probe (synthetic data only): lipidomics in the app: a second copy, a refused copy, and a refused analysis after a
# successful one. Lines starting R6A are the page's texts and the files on disk.
for (e in parse(testthat::test_path("test-e2e-ux-export-buttons.R"))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e)
r6a_say <- function(...) cat("R6A|", ..., "\n")
r6a_text <- function(driver, id) gsub("\\s+", " ", driver$get_js(sprintf("(document.getElementById(%s)||{}).textContent||'(none)'", jsonlite::toJSON(id, auto_unbox = TRUE))))
r6a_visible <- function(driver, testid) isTRUE(driver$get_js(sprintf("(function(){var e=document.querySelector(\"[data-testid='%s']\"); return !!(e && e.offsetParent!==null);})()", testid)))
r6a_clear <- function(driver) driver$run_js("document.querySelectorAll('.shiny-notification').forEach(function(n){n.remove();});")
test_that("r6 lipid app", {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[["lipid_canonical"]]
  omic <- "lipidomics"; T <- 240000L; case_id <- "R6-lipid"
  app <- .uxf_start(case_id, omic); driver <- app$driver; base <- app$base
  da <- function(x) e2e_input_id(omic, "da", x); sm <- function(x) e2e_input_id(omic, "summary", x)
  src <- file.path(base, "scripts", omic)
  reports <- function(when) {
    files <- list.files(base, "[.](docx|html)$", recursive = TRUE, full.names = TRUE)
    files <- files[grepl("report", basename(files), ignore.case = TRUE)]
    r6a_say("reports on disk", when, ":", paste(substr(tools::md5sum(files), 1, 8), sub(paste0(base, "/"), "", files, fixed = TRUE), collapse = " ; "))
  }
  tables <- function(when) {
    files <- list.files(file.path(base, "results_summary", omic, "Publication_tables"), recursive = TRUE, full.names = TRUE)
    da_files <- list.files(list.files(file.path(base, "results", omic), "^d[ae]_", full.names = TRUE), recursive = TRUE, full.names = TRUE)
    show <- function(f) paste(substr(tools::md5sum(f), 1, 8), basename(f), collapse = " ; ")
    r6a_say("published tables", when, ":", show(files)); r6a_say("analysis folder", when, ":", show(da_files))
  }
  press <- function(action, wait = 20) { r6a_clear(driver); e2e_click_summary_action(driver, omic, action); Sys.sleep(wait); e2e_wait_for_idle(driver, timeout = T)
    r6a_say("pressed", action, "| note:", .uxf_notes(driver), "| copy status:", r6a_text(driver, sm("copy_status")), "| download shown:", r6a_visible(driver, "lipid-summary-download-report")) }
  page <- function(when) { e2e_switch_workflow_tab(driver, omic, "de", timeout = T); Sys.sleep(5)
    r6a_say("analysis page", when, "| status:", r6a_text(driver, da("da_status")), "| formula box:", driver$get_js(sprintf("(document.getElementById('%s')||{}).value", da("formula_string"))),
      "| tab:", substr(r6a_text(driver, da("da_summary_stats")), 1, 500), "| table rows text:", substr(r6a_text(driver, da("da_results_table")), 1, 250)) }
  record <- function(when) { r <- jsonlite::read_json(file.path(src, "analysis_record.json"), simplifyVector = FALSE); d <- r$analyses$differential_abundance
    r6a_say("record", when, "| formula", d$model$formula_used, "| parameters", paste(vapply(d$parameters, function(p) paste0(p$name, "=", paste(unlist(p$value), collapse = ",")), ""), collapse = "; ")) }
  report <- function(when) { f <- e2e_get_download(driver, sm("download_report"), artifact_dir = e2e_case_artifact_dir(case_id), filename = paste0(when, ".docx"))
    out <- tempfile(fileext = ".md"); rmarkdown::pandoc_convert(normalizePath(f), to = "plain", output = out, options = "--wrap=none"); x <- readLines(out, warn = FALSE)
    cat(paste0("R6A| report ", when, "| ", substr(x[grepl("No differential|using the formula|was not tested|below 0|refus", x)], 1, 1300)), sep = "\n") }
  run <- function(formula, q) { e2e_switch_workflow_tab(driver, omic, "de", timeout = T); e2e_set_input_and_idle(driver, da("formula_string"), formula, timeout = T)
    e2e_set_input_and_idle(driver, da("da_q_val_thresh"), q, timeout = T); r6a_clear(driver); e2e_click_da_run(driver, omic, timeout = T)
    for (i in 1:8) { Sys.sleep(4); r6a_say("run", formula, q, "| note:", .uxf_notes(driver)) }; e2e_wait_for_idle(driver, timeout = T) }
  e2e_with_failure_artifacts(driver, case_id, {
    e2e_wait_for_selector(driver, "lipid-tab-import", timeout = 60000L)
    e2e_upload_lane_inputs(driver, lane); e2e_click_process_import(driver, omic)
    e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = T)
    e2e_complete_lipid_design_from_manifest(driver, lane, timeout = T)
    e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = T)
    e2e_run_lipid_qc_finalize(driver, timeout = T); e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = T)
    e2e_run_lipid_normalization_export(driver, timeout = T); e2e_wait_for_step_status(driver, omic, "normalization", "complete", timeout = T)
    e2e_run_lipid_da(driver, expected_assays = unlist(lane$assays), timeout = T); e2e_wait_for_step_status(driver, omic, "differential_analysis", "complete", timeout = T)
    page("after the first run")
    e2e_switch_workflow_tab(driver, omic, "summary", timeout = T); e2e_wait_for_idle(driver, timeout = T)
    e2e_set_input_and_idle(driver, sm("experiment_label"), case_id, timeout = 60000L)
    press("save_workflow_args"); press("copy_publication"); press("generate_report", 60); reports("after report 1"); tables("after copy 1"); report("one")
    # second copy
    press("copy_publication"); reports("after copy 2"); testthat::expect_false(r6a_visible(driver, "lipid-summary-download-report"))
    press("generate_report", 60); reports("after report 2"); testthat::expect_true(r6a_visible(driver, "lipid-summary-download-report")); report("two")
    # a copy that is refused: the analysis was run again and not saved; the report file is not moved
    run("~ 0 + group", 0.1); page("after the second run, threshold 0.1")
    e2e_switch_workflow_tab(driver, omic, "summary", timeout = T)
    press("copy_publication"); reports("after the refused copy")
    press("save_workflow_args"); press("copy_publication"); reports("after copy 3"); press("generate_report", 60); reports("after report 3"); report("three"); tables("after copy 3"); record("after run 2")
    # a refused analysis after the success
    run("~ group", 0.01); page("after the refused run")
    r6a_say("step status:", tryCatch(paste(capture.output(str(e2e_state_digest(driver)$tab_status)), collapse = " "), error = conditionMessage))
    e2e_switch_workflow_tab(driver, omic, "summary", timeout = T)
    press("copy_publication"); press("save_workflow_args"); press("copy_publication"); press("generate_report", 60); reports("after the refused run"); tables("after the refused run"); record("after the refused run")
    if (r6a_visible(driver, "lipid-summary-download-report")) report("four")
    settings <- readLines(file.path(src, "study_parameters.txt"), warn = FALSE); cat(paste0("R6A| settings| ", grep("formula|Threshold|thresh|refus", settings, value = TRUE, ignore.case = TRUE)), sep = "\n")
  })
})
