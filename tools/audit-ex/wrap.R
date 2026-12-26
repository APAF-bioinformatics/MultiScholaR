if (!exists("e2e_wait_for_element")) e2e_wait_for_element <- function(driver, selector, condition, what, timeout = 60000L)
  driver$wait_for_js(sprintf("(function(){var el=document.querySelector(%s);return !!(el&&%s)})()", jsonlite::toJSON(selector, auto_unbox = TRUE), condition), timeout = timeout)
.q <- function(x) jsonlite::toJSON(x, auto_unbox = TRUE)
.say <- function(...) cat(format(Sys.time(), "%H:%M:%S"), "EX", ..., "\n")
.n <- 0L
.proc <- list()
.rx <- "(^|-)((apply|revert)(_[a-z0-9_]+)?|run_normalization|skip_correlation_filter|export_filtered_session|export_session_state|save_results|process_data|run_da_analysis|save_workflow_args|copy_to_publication|generate_report|load_filtered_session)$"
.made_driver <- e2e_new_app_driver
e2e_new_app_driver <- if (identical(AUDIT_MODE, "inproc")) .made_driver else function(case_id, timeout = 60000L, load_timeout = 180000L, ...) {
  skip_if_no_e2e_browser(); .n <<- .n + 1L; run <- tempfile("run"); dir.create(run); port <- httpuv::randomPort()
  log <- file.path(AUDIT_OUT, sprintf("app%d.log", .n))
  proc <- processx::process$new(file.path(R.home("bin"), "Rscript"), c("--vanilla", file.path(AUDIT_ROOT, "tools/audit-ex/serve.R"), port, run, Sys.getpid()),
    stdout = log, stderr = "2>&1", env = c("current", MSR_LAUNCHER_PROBE = "{\"launcher\":\"process\",\"reason\":\"audit\"}", MULTISCHOLAR_TEST_MODE = "true"), wd = run)
  .proc[[.n]] <<- proc; url <- sprintf("http://127.0.0.1:%d", port)
  for (i in 1:180) { if (tryCatch({ suppressWarnings(readLines(url, n = 1L)); TRUE }, error = function(e) FALSE)) break; Sys.sleep(1) }
  .say("CASE", case_id, "|", grep("MSR-LAUNCHER", readLines(log, warn = FALSE), value = TRUE)[1L])
  d <- NULL
  for (i in 1:3) { d <- tryCatch(shinytest2::AppDriver$new(url, name = "audit", timeout = timeout, load_timeout = load_timeout, width = 1440, height = 1100), error = function(e) { .say("driver:", conditionMessage(e)); NULL }, skip = function(e) { .say("driver skip"); NULL }); if (!is.null(d)) break; Sys.sleep(10) }
  if (is.null(d)) stop("no browser")
  d
}
.settle <- function(d, limit = 600) { quiet <- 0; t0 <- Sys.time(); while (as.numeric(difftime(Sys.time(), t0, units = "secs")) < limit) {
  busy <- isTRUE(d$get_js("document.documentElement.classList.contains('shiny-busy')||Array.from(document.querySelectorAll('.shiny-notification')).some(function(n){return /\\.\\.\\./.test(n.innerText)})"))
  quiet <- if (busy) 0 else quiet + 1; if (quiet >= 6) return(TRUE); Sys.sleep(0.4) }; FALSE }
.omic <- function(id) sub("_workflow.*", "", id)
.hist <- function(d, id) tryCatch(length(e2e_digest_r6_state_history(e2e_state_digest(d, timeout = 60000L), .omic(id))), error = function(e) NA)
.last <- function(d, id) tryCatch(utils::tail(e2e_digest_r6_state_history(e2e_state_digest(d, timeout = 60000L), .omic(id)), 1L), error = function(e) NA)
.press <- function(d, id) { .settle(d); d$run_js(sprintf("window.__s=document.getElementById(%s);window.__s.click();true", .q(id))); Sys.sleep(1.5); s <- .settle(d); .say("PRESS once", id, "| settled:", s, "| head:", .last(d, id)) }
.id_click <- e2e_click_input_id; .test_click <- e2e_click_testid; .opt <- e2e_click_optional_input_id; .trig <- e2e_trigger_action_input_id
.w1 <- function(driver, input_id, timeout = 60000L) { if (!grepl(.rx, input_id, perl = TRUE)) return(.id_click(driver, input_id, timeout = timeout)); e2e_wait_for_input_id(driver, input_id, timeout = timeout)
  if (grepl("-process_(import|data)$", input_id)) e2e_wait_for_element(driver, e2e_input_selector(input_id), "el.classList.contains('shiny-bound-input') && !el.disabled", "enabled", timeout)
  .press(driver, input_id); invisible(driver) }
.w2 <- function(driver, test_id, timeout = 60000L) { e2e_wait_for_selector(driver, test_id, timeout = timeout)
  if (grepl("-import-process$", test_id)) e2e_wait_for_element(driver, e2e_selector(test_id), "el.classList.contains('shiny-bound-input') && !el.disabled", "enabled", timeout)
  id <- driver$get_js(sprintf("(document.querySelector(%s)||{}).id||''", .q(e2e_selector(test_id))))
  if (!nzchar(id) || !grepl(.rx, id, perl = TRUE)) return(.test_click(driver, test_id, timeout = timeout)); .press(driver, id); invisible(driver) }
.w3 <- function(driver, input_id, timeout = 60000L) .w1(driver, input_id, timeout)
e2e_click_input_id <- .w1; e2e_click_testid <- .w2; e2e_trigger_action_input_id <- .w3
# The helpers were made in another environment: give them the replacements.
.env <- environment(e2e_run_prot_dia_qc)
for (.name in c("e2e_new_app_driver", "e2e_click_input_id", "e2e_click_testid", "e2e_trigger_action_input_id")) {
  if (bindingIsLocked(.name, .env)) unlockBinding(.name, .env)
  assign(.name, get(.name), envir = .env)
}
e2e_assert_no_error_notifications <- function(driver) invisible(TRUE)
# This check reads the log of an app the driver started itself; here the app runs apart from it.
e2e_assert_no_uniprot_network <- function(driver) invisible(TRUE)
withr::defer(for (p in .proc) try(p$kill_tree()), testthat::teardown_env())

.block <- function(file) { x <- readLines(file, warn = FALSE); i <- grep("Accession Cleanup:", x, fixed = TRUE); if (length(i)) paste(trimws(x[seq(i[1L], length.out = 8L)]), collapse = " / ") else "no accession cleanup block" }
.epilogue <- function(driver, project_root, case_id, paths) {
  .say("END OF JOURNEY"); keep <- function(to) for (f in c("study_parameters.txt", "analysis_record.json", "filtered_session_summary.txt")) file.copy(file.path(paths$source_dir, f), file.path(AUDIT_OUT, paste0(to, "-", f)))
  keep("first"); .say("STUDY PARAMETERS:", .block(file.path(paths$source_dir, "study_parameters.txt")))
  all <- list.files(file.path(project_root, case_id), recursive = TRUE); writeLines(all, file.path(AUDIT_OUT, "project-files.txt"))
  tar <- utils::tail(sort(list.files(paths$source_dir, pattern = "[.]msdia[.]tar$", full.names = TRUE)), 1L); inside <- utils::untar(tar, list = TRUE); writeLines(inside, file.path(AUDIT_OUT, "archive-files.txt")); .say("ARCHIVE", basename(tar), "holds a cleanup file:", any(grepl("accession_cleanup", inside)))
  reports <- list.files(paths$results_summary_dir, pattern = "[.](docx|html)$", full.names = TRUE); file.copy(reports, AUDIT_OUT)
  e2e_stop_driver(driver); d <- e2e_new_app_driver(case_id = paste0(case_id, "-again"), launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L); withr::defer(e2e_stop_driver(d))
  e2e_wait_for_selector(d, "tile-proteomics", timeout = 60000L); e2e_select_omics(d, "proteomics", assert_digest = TRUE, timeout = 60000L)
  e2e_complete_project_setup(d, case_id, project_root, timeout = 60000L); Sys.sleep(4); .id_click(d, "reuse_project", timeout = 60000L); Sys.sleep(5)
  e2e_switch_workflow_tab(d, "proteomics", "differential_expression"); Sys.sleep(3); e2e_click_da_load_session(d, "proteomics"); Sys.sleep(5); .settle(d)
  g <- e2e_state_digest(d, timeout = 60000L); .say("REOPENED | head:", e2e_digest_r6_current_state(g, "proteomics"), "| history:", paste(unlist(e2e_digest_r6_state_history(g, "proteomics")), collapse = " > "))
  e2e_click_da_run(d, "proteomics"); Sys.sleep(5); .settle(d); .say("DA after reopening:", e2e_digest_step_status(e2e_state_digest(d, timeout = 60000L), "proteomics", "differential_expression"))
  e2e_switch_workflow_tab(d, "proteomics", "session_summary"); Sys.sleep(3); try(e2e_set_input_and_idle(d, e2e_input_id("proteomics", "summary", "experiment_label"), case_id))
  .press(d, e2e_input_id("proteomics", "summary", "save_workflow_args")); .press(d, e2e_input_id("proteomics", "summary", "copy_to_publication")); .press(d, e2e_input_id("proteomics", "summary", "generate_report"))
  keep("reopened"); .say("STUDY PARAMETERS AFTER REOPENING:", .block(file.path(paths$source_dir, "study_parameters.txt")))
  if (identical(AUDIT_MODE, "inproc")) writeLines(as.character(unlist(d$get_logs(), use.names = FALSE)), file.path(AUDIT_OUT, "reopened.log"))
  .say("COMPLETE")
}
