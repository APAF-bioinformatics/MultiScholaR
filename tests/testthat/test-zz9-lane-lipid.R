library(testthat)
# Audit probe (not for merge): the lane's own window, with what the Summary tab says at each step.
h <- new.env(parent = environment())
for (e in parse(testthat::test_path("test-ux-fix2-rds-load-e2e.R"))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, h)
zz9Report <- function(original, omic) function(driver, lane, project_base_dir, experiment_label, case_id, description, timeout = 240000L) {
  id <- function(x) e2e_input_id(omic, "summary", x); prefix <- c(lipidomics = "lipid", metabolomics = "metab")[[omic]]
  cat("\n#### report of", experiment_label, "####\n"); e2e_wait_for_idle(driver, timeout = timeout); zzNotes(driver, "after the analysis")
  e2e_switch_workflow_tab(driver, omic, "summary", timeout = timeout); e2e_set_input_and_idle(driver, id("experiment_label"), experiment_label, timeout = timeout); e2e_set_input_and_idle(driver, id("description"), description, timeout = timeout)
  for (b in c("save_workflow_args", "copy_publication", "generate_report")) { zzClear(driver); Sys.sleep(1); e2e_click_summary_action(driver, omic, b); Sys.sleep(10); e2e_wait_for_idle(driver, timeout = timeout); zzNotes(driver, b); cat("   copy status:", zzText(driver, paste0("#", id("copy_status"))), "\n") }
  link <- driver$get_js(sprintf("(document.getElementById(%s).getAttribute('href') || 'no link')", jsonlite::toJSON(id("download_report"), auto_unbox = TRUE))); cat("   report link:", link, "\n")
  if (identical(link, "no link")) { g <- as.character(unlist(driver$get_logs()$message)); cat("-- app log --", utils::tail(substr(grep("ERROR|WARN|rror|refus|REPORT", g, value = TRUE), 1, 400), 40), sep = "\n   "); cat("\n") }
  e2e_click_summary_action(driver, omic, "export_session"); invisible(NULL)
}
h$e2e_run_lipid_summary_report <- zz9Report(e2e_run_lipid_summary_report, "lipidomics")
test_that("the lane's lipidomics new import after a load, step by step", h$.rds_journey("lipidomics", "lipid_canonical", ruv = TRUE, reimport = TRUE))
