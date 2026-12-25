# Probe only (synthetic data). The app as a user starts it: the RUV design panel is not switched off.
e2e_launch_spec <- function(launch_surface = c("run_app", "app_dir")) {
  app_project_dir <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
  function() {
    setwd(app_project_dir)
    options(multischolar.test_mode = TRUE)
    pkgload::load_all(export_all = FALSE, helpers = FALSE, attach_testthat = FALSE)
    run_app(test_mode = TRUE)
  }
}
T_ <- 240000L
pr_say <- function(tag, ...) cat(paste0("PR|", tag, "| ", ..., collapse = "\n"), "\n")
pr_step <- function(tag, label, expr) {
  pr_say(tag, "STAGE ", label)
  tryCatch({ force(expr); TRUE }, error = function(e) { pr_say(tag, "PRERR ", label, ": ", substr(gsub("\\s+", " ", conditionMessage(e)), 1, 500)); FALSE })
}
pr_notes <- function(driver) driver$get_js(paste0("Array.from(document.querySelectorAll('.shiny-notification, .modal.show .modal-body'))",
  ".map(function(n){return n.textContent.replace(/\\s+/g,' ').trim();}).join(' || ')"))
pr_clear <- function(driver) {
  driver$run_js("document.querySelectorAll('.shiny-notification').forEach(function(n){n.remove();});")
}
pr_app <- function(tag, omic, env = parent.frame()) {
  root <- file.path(tempdir(), paste0(tag, "-", Sys.getpid())); dir.create(root, showWarnings = FALSE)
  driver <- e2e_new_app_driver(case_id = tag, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver), envir = env)
  e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
  e2e_select_omics(driver, omic, timeout = 60000L)
  e2e_complete_project_setup(driver, tag, root, timeout = 60000L)
  base <- e2e_project_base_dir(root, tag)
  list(driver = driver, root = root, base = base, source = file.path(base, "scripts", omic),
    summary = file.path(base, "results_summary", omic), tag = tag, omic = omic)
}
pr_record <- function(app) {
  path <- file.path(app$source, "analysis_record.json")
  if (!file.exists(path)) return(pr_say(app$tag, "RECORD none"))
  record <- jsonlite::read_json(path, simplifyVector = FALSE)
  json <- function(x, n) substr(as.character(jsonlite::toJSON(x, auto_unbox = TRUE, null = "null", digits = 6)), 1, n)
  for (step in record$steps) pr_say(app$tag, "STEP ", step$state, " op=", step$operation, " out=", json(step$outcomes, 900), " par=",
    substr(paste(vapply(step$parameters, function(p) paste0(p$name, "=", paste(unlist(p$value$value %||% p$value), collapse = ",")), ""), collapse = "; "), 1, 700))
  da <- record$analyses$differential_abundance
  if (is.null(da)) pr_say(app$tag, "DA none") else {
    model <- da$model; model$da_residual_df <- NULL; model$ruv_df_adjustment <- NULL
    pr_say(app$tag, "DA model=", json(model, 1200))
    pr_say(app$tag, "DA par=", paste(vapply(da$parameters, function(p) paste0(p$name, "=", paste(unlist(p$value$value %||% p$value), collapse = ",")), ""), collapse = "; "),
      " results=", length(da$results), " failures=", length(da$failures))
  }
}
pr_button <- function(app, action) {
  id <- paste0(c(proteomics = "prot", metabolomics = "metab", lipidomics = "lipid", transcriptomics = "trx")[[app$omic]], "-summary-",
    c(save = "save-args", copy = "copy-publication", report = "generate-report")[[action]])
  e2e_switch_workflow_tab(app$driver, app$omic, if (app$omic == "proteomics") "session_summary" else "summary")
  Sys.sleep(1); e2e_wait_for_idle(app$driver, timeout = T_)
  pr_clear(app$driver)
  e2e_click_testid(app$driver, id, timeout = 60000L)
  Sys.sleep(4); e2e_wait_for_idle(app$driver, timeout = T_); Sys.sleep(4)
  pr_say(app$tag, "NOTES after ", action, ": ", substr(pr_notes(app$driver), 1, 1600))
}
pr_docx <- function(app) grep("analysis_record", list.files(app$summary, pattern = "[.]docx$", recursive = TRUE, full.names = TRUE), value = TRUE, invert = TRUE)
# Press Generate Report; print the page's notices, whether a new Word file appeared and, if so, its text.
pr_report <- function(app, label, record = TRUE) {
  before <- if (length(pr_docx(app))) file.mtime(pr_docx(app)) else NULL
  pr_say(app$tag, "===== REPORT ", label, " =====")
  if (record) pr_record(app)
  pr_button(app, "report")
  files <- pr_docx(app)
  new <- if (length(files)) files[!file.mtime(files) %in% before] else character()
  if (!length(new)) return(pr_say(app$tag, "NO NEW WORD FILE (", label, ")"))
  out <- tempfile(fileext = ".md")
  rmarkdown::pandoc_convert(normalizePath(new[[1L]]), to = "plain", output = out, options = "--wrap=none")
  lines <- readLines(out, warn = FALSE, encoding = "UTF-8")
  pr_say(app$tag, paste0("DOC ", label, ": "), "")
  cat(paste0("PRDOC|", app$tag, "|", label, "| ", lines[nzchar(trimws(lines))]), sep = "\n")
}
pr_name <- function(app) e2e_set_input_and_idle(app$driver, e2e_input_id(app$omic, "summary", "experiment_label"), app$tag, timeout = T_)
