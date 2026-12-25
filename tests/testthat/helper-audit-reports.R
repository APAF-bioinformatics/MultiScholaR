# Audit helper (synthetic data only)
aud_print <- function(path, source_dir, tag) {
  out <- tempfile(fileext = ".md")
  rmarkdown::pandoc_convert(normalizePath(path), to = "plain", output = out, options = "--wrap=none")
  lines <- readLines(out, warn = FALSE, encoding = "UTF-8")
  cat(paste0("AUD|", tag, "| ", lines[nzchar(trimws(lines))]), sep = "\n")
  record <- jsonlite::read_json(file.path(source_dir, "analysis_record.json"), simplifyVector = FALSE)
  for (step in record$steps) cat("AUDSTEP|", tag, "|", step$state, "op", step$operation, "rows", unlist(step$dimensions$rows), "cols",
    unlist(step$dimensions$columns), "| desc", step$description, "| out",
    substr(as.character(jsonlite::toJSON(step$outcomes, auto_unbox = TRUE, null = "null")), 1, 700), "| par",
    substr(paste(vapply(step$parameters, function(p) paste0(p$name, "=", paste(unlist(p$value), collapse = ",")), ""), collapse = "; "), 1, 900), "\n")
}
aud_gone <- function(driver, omic, state, timeout = 60) {
  until <- Sys.time() + timeout
  while (Sys.time() < until) {
    digest <- tryCatch(e2e_state_digest(driver), error = function(e) NULL)
    if (!is.null(digest) && !(state %in% unlist(e2e_digest_r6_state_history(digest, omic)))) return(invisible(TRUE))
    Sys.sleep(1)
  }
  stop("state not undone: ", state)
}
aud_app <- function(case_id, omic, env = parent.frame()) {
  root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid())); dir.create(root, showWarnings = FALSE)
  driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver), envir = env)
  e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
  e2e_select_omics(driver, omic, timeout = 60000L)
  e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
  list(driver = driver, root = root, base = e2e_project_base_dir(root, case_id))
}
# renders a project of the application with the first analysis' settings file put back
r3_stale <- function(paths, tag, template, omic) {
  for (d in c(qc_figures_dir = "QC_figures", publication_figures_dir = "Publication_figures", publication_tables_dir = "Publication_tables"))
    if (is.null(paths[[names(which(c(qc_figures_dir = "QC_figures", publication_figures_dir = "Publication_figures", publication_tables_dir = "Publication_tables") == d))]]))
      paths[[names(which(c(qc_figures_dir = "QC_figures", publication_figures_dir = "Publication_figures", publication_tables_dir = "Publication_tables") == d))]] <- file.path(paths$results_summary_dir, d)
  stopifnot(file.copy(system.file("reports", omic, template, package = "MultiScholaR"), file.path(paths$source_dir, template), overwrite = TRUE))
  had <- exists("project_dirs", envir = .GlobalEnv, inherits = FALSE); old <- if (had) get("project_dirs", envir = .GlobalEnv)
  on.exit(if (had) assign("project_dirs", old, envir = .GlobalEnv) else rm("project_dirs", envir = .GlobalEnv))
  assign("project_dirs", stats::setNames(list(paths), omic), envir = .GlobalEnv)
  out <- NULL
  log <- utils::capture.output(suppressWarnings(suppressMessages(out <- RenderReport(omic, "stale", rmd_filename = template, output_format = "word_document"))))
  if (is.null(out)) cat(c("AUD STALE RENDER FAILED", utils::tail(log, 20)), sep = "\n") else aud_print(out, paths$source_dir, tag)
}
