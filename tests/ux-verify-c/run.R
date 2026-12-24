# Checks for the UX audit's verification (throwaway branch, made-up data only). From the package root:
#   UXVC_OUT=uxvc-out Rscript tests/ux-verify-c/run.R <case> [<omic>]
arguments <- commandArgs(trailingOnly = TRUE)
case <- arguments[[1L]]; omic <- if (length(arguments) > 1L) arguments[[2L]] else "none"
out <- file.path(Sys.getenv("UXVC_OUT", "uxvc-out"), paste(case, omic, sep = "_"))
dir.create(out, recursive = TRUE, showWarnings = FALSE); out <- normalizePath(out)
Sys.setenv(MULTISCHOLAR_E2E_ARTIFACT_DIR = file.path(tempdir(), "failure-artifacts"))
package <- normalizePath(".")
suppressMessages(pkgload::load_all(package, quiet = TRUE, export_all = TRUE, helpers = FALSE))
h <- new.env(parent = asNamespace("MultiScholaR"))
for (file in c("helper-e2e-manifest.R", "helper-e2e-browser.R", "helper-gui-entry.R")) sys.source(file.path("tests", "testthat", file), envir = h)
sys.source(file.path("tests", "ux-verify-c", "capture.R"), envir = globalenv())
uxCaptureStart(out)
h$e2e_launch_spec <- function(launch_surface = "run_app") {
  launch <- function() {
    setwd(app_root); options(warn = 0); options(multischolar.test_mode = TRUE); options(MultiScholaR.ruv_design_panel = FALSE)
    pkgload::load_all(export_all = FALSE, helpers = FALSE, attach_testthat = FALSE)
    if (nzchar(Sys.getenv("UXVC_PATCH"))) {      # only the message text is made valid; nothing else changes
      shown <- get("showNotification", asNamespace("shiny"))
      utils::assignInNamespace("showNotification", function(ui, ...) shown(if (is.character(ui)) iconv(ui, "UTF-8", "UTF-8", sub = "byte") else ui, ...), "shiny")
    }
    run_app(test_mode = TRUE)
  }
  environment(launch) <- list2env(list(app_root = package), parent = globalenv())
  launch
}
LONG <- 240000L
log_file <- file.path(out, "record.jsonl")
rec <- function(label, ...) {
  x <- list(at = format(Sys.time(), "%H:%M:%S"), label = label, ...)
  line <- jsonlite::toJSON(x, auto_unbox = TRUE, null = "null", na = "string")
  cat(line, "\n", sep = "", file = log_file, append = TRUE)
  cat(substr(line, 1, 3000), "\n", sep = ""); flush(stdout())
}
new_app <- function(name) {
  x <- new.env(); x$name <- name; x$label <- paste0("vc_", name)
  x$root <- file.path(tempdir(), paste0(name, sample(1e6, 1))); dir.create(x$root, recursive = TRUE); x$root <- normalizePath(x$root)
  for (k in 1:3) {
    d <- tryCatch(h$e2e_new_app_driver(case_id = name, launch_surface = "run_app", timeout = 90000L, load_timeout = 300000L), error = function(e) e)
    if (!inherits(d, "error")) break
    if (!grepl("debugging port", paste(conditionMessage(d), conditionMessage(d$parent %||% d)))) stop(d)
    Sys.sleep(20)
  }
  if (inherits(d, "error")) stop(d)
  x$d <- d; .ux$console_seen <- 0L
  h$e2e_wait_for_selector(d, paste0("tile-", omic), timeout = 60000L)
  h$e2e_select_omics(d, omic, timeout = 60000L)
  h$e2e_complete_project_setup(d, x$label, x$root, timeout = 60000L)
  h$e2e_wait_for_selector(d, paste0(prefix, if (omic == "proteomics") "-tab-setup" else "-tab-import"), timeout = 120000L)
  x$paths <- switch(omic, proteomics = h$e2e_proteomics_project_paths(x$root, x$label), metabolomics = h$e2e_metabolomics_project_paths(x$root, x$label),
    lipidomics = h$e2e_lipidomics_project_paths(x$root, x$label), list(base_dir = h$e2e_project_base_dir(x$root, x$label),
      source_dir = file.path(h$e2e_project_base_dir(x$root, x$label), "scripts", "transcriptomics")))
  if (omic == "proteomics") h$guiEntryInstallUniprotCache(x$paths)
  say(x, "app open")
  x
}
close_app <- function(x) {
  parts <- tryCatch(uxLogParts(x$d), error = function(e) NULL)
  if (!is.null(parts)) {
    browser <- vapply(parts$entries, function(e) paste(e$location[[1L]], e$level[[1L]], e$message[[1L]]), "")
    lines <- c("---- browser and driver ----", browser, "---- app stderr ----", parts$stderr, "---- app stdout ----", parts$stdout)
    writeLines(substr(iconv(lines, "", "UTF-8", sub = "byte"), 1, 1500), file.path(out, paste0("log-", x$name, ".txt")), useBytes = TRUE)
  }
  setTimeLimit(elapsed = 60, transient = TRUE); try(x$d$stop(), silent = TRUE); setTimeLimit()
}
js <- function(x, code, ...) tryCatch(x$d$get_js(sprintf(code, ...), timeout = 20000), error = function(e) paste("JS ERROR", conditionMessage(e)))
q <- function(s) jsonlite::toJSON(s, auto_unbox = TRUE)
text <- function(x, id) js(x, "(function(){var e=document.getElementById(%s);return e?(e.innerText||e.textContent||''):null;})()", q(id))
value <- function(x, id) js(x, "(function(){var e=document.getElementById(%s);return e?e.value:null;})()", q(id))
options_of <- function(x, id) js(x, "(function(){var e=document.getElementById(%s);if(!e){return null;}if(e.selectize){return JSON.stringify(Object.values(e.selectize.options).map(function(o){return o.label||o.text||o.value;}));}return JSON.stringify(Array.from(e.options).map(function(o){return o.text;}));})()", q(id))
# What the user sees after an action: messages shown since the last look, open questions, red boxes, connection.
say <- function(x, label, shot = FALSE, wait = 60000, duration = 700) {
  idle <- uxIdle(x$d, duration = duration, timeout = wait)
  s <- uxState(x$d)
  if (is.null(s)) { rec(label, page = "did not answer", idle = idle, note = .ux$idle_note); return(invisible(NULL)) }
  one <- function(k) unique(vapply(k, function(z) paste0(if (grepl("error", z$class %||% "")) "[error] " else if (grepl("warning", z$class %||% "")) "[warning] " else "", z$text), ""))
  rec(label, idle = idle, messages = as.list(one(s$notifications_shown_since_last_capture)), still_shown = as.list(one(s$notifications)),
    question = lapply(s$modals, `[[`, "text"), boxes = as.list(substr(one(s$alerts), 1, 700)), disconnected = s$disconnected, busy = s$app_busy)
  if (shot) try(uxPng(x$d, file.path(out, paste0(gsub("[^A-Za-z0-9]+", "_", paste(x$name, label)), ".png")), 1440L, s$page_height), silent = TRUE)
  invisible(s)
}
status <- function(x, label) {
  g <- tryCatch(h$e2e_state_digest(x$d, timeout = 20000L), error = function(e) NULL)
  if (is.null(g)) return(rec(label, digest = "none"))
  rec(label, steps = g$step_status_per_omic[[omic]], current = tryCatch(h$e2e_digest_r6_current_state(g, omic), error = function(e) NA), history = as.list(h$e2e_digest_r6_state_history(g, omic)))
}
step <- function(label, code) {
  uxProgress("== %s", label)
  tryCatch({ force(code); TRUE }, error = function(e) { rec(paste("STEP FAILED:", label), error = substr(conditionMessage(e), 1, 1500)); FALSE })
}
prefix <- switch(omic, proteomics = "prot", metabolomics = "metab", lipidomics = "lipid", transcriptomics = "trx", "none")
id <- function(s, i) h$e2e_input_id(omic, s, i)
b <- function(i) id("design", paste0("builder-", i))
set <- function(x, i, v) h$e2e_set_input_and_idle(x$d, i, v, timeout = 20000L)
pick <- function(x, i, v, multiple = TRUE) h$e2e_set_selectize_values(x$d, i, v, timeout = 60000L, multiple = multiple)
press <- function(x, i, wait = 30000L) { h$e2e_wait_for_input_id(x$d, i, timeout = 30000L); js(x, "(function(){document.getElementById(%s).click();return true;})()", q(i)); uxIdle(x$d, timeout = wait) }
tab <- function(x, t) h$e2e_switch_workflow_tab(x$d, omic, t, timeout = 60000L)
design_tab <- function(x) tab(x, if (omic == "proteomics") "design_matrix" else "design")
da_tab <- function(x) tab(x, if (omic == "proteomics") "differential_expression" else "de")
step_name <- function(s) switch(s, design = "design_matrix", da = if (omic == "proteomics") "differential_expression" else "differential_analysis", import = "setup_import", s)
until <- function(x, s, minutes = 6) h$e2e_wait_for_step_status(x$d, omic, step_name(s), "complete", timeout = as.integer(minutes * 60000))
table_text <- function(x) js(x, "(function(){var e=document.getElementById(%s);if(!e){return null;}return Array.from(e.querySelectorAll('tr')).map(function(r){return Array.from(r.children).map(function(c){return c.innerText.trim();}).join(' | ');}).join(' // ');})()", q(b("data_table")))
answer_resave <- function(x) { i <- id("design", "confirm_design_resave"); if (isTRUE(js(x, "(function(){var e=document.getElementById(%s);return !!(e&&e.offsetParent);})()", q(i)))) { rec("the question about later steps was answered with yes"); press(x, i, 60000L) } }
save_design <- function(x, label, shot = FALSE) { press(x, b("save_results"), 60000L); say(x, label, shot); answer_resave(x); say(x, paste(label, "(after any question)")) }

# ---- made-up data -----------------------------------------------------------------------------------------------------
files <- file.path(tempdir(), "made-up"); dir.create(files)
runs12 <- c(paste0("KO_", 1:6), paste0("WT_", 1:6)); group12 <- rep(c("KO", "WT"), each = 6); batch12 <- c(1, 1, 1, 2, 2, 3, 1, 2, 2, 3, 3, 3)
feature_table <- function(path, runs = runs12, group = group12, batch = batch12, n = 60, seed = 7, extra = NULL, text_id = TRUE) {
  set.seed(seed)
  base <- rnorm(n, 18, 1.5); diff <- c(rep(1.5, 12), rep(0, n - 12)); b2 <- rnorm(n, 0, 1.2); b3 <- rnorm(n, 0, 1.2)
  m <- sapply(seq_along(runs), function(i) 2^(base + diff * (group[i] == "KO") + b2 * (batch[i] == 2) + b3 * (batch[i] == 3) + rnorm(n, 0, 0.25)))
  colnames(m) <- runs
  # text IDs and "Name": numeric IDs stop the differential analysis in both omics, and "Metabolite name" is not read as a name in lipidomics (attempt 1)
  x <- data.frame("Alignment ID" = if (text_id) sprintf("F%03d", seq_len(n)) else seq_len(n), "Average Rt(min)" = round(runif(n, 1, 12), 2), "Average Mz" = round(runif(n, 100, 900), 4),
    "Name" = paste0("Compound ", seq_len(n)), "Adduct type" = "[M+H]+", round(m, 1), check.names = FALSE)
  if (!is.null(extra)) x <- cbind(x, extra)
  utils::write.table(x, path, sep = "\t", row.names = FALSE, quote = FALSE); path
}
import_table <- function(x, path, sanitize = FALSE, process = TRUE) {
  try(set(x, id("import", "sanitize_names"), sanitize), silent = TRUE)
  h$e2e_upload_file(x$d, id("import", "assay1_file_std"), path); uxIdle(x$d, timeout = 60000)
  if (process) { h$e2e_click_testid(x$d, paste0(prefix, "-import-process"), timeout = 60000L); until(x, "import", 3) }
}
assign_groups <- function(x, groups, only = NULL) {          # `groups`: named run -> group
  set(x, b("main_tabs"), "Factors")
  for (g in unique(groups)) { set(x, b("new_factor"), g); press(x, b("add_factor")) }
  set(x, b("main_tabs"), "Assign Metadata")
  for (g in unique(groups)) { pick(x, b("selected_runs"), names(groups)[groups == g]); h$e2e_wait_for_input_id(x$d, b("replicate_start"), timeout = 30000L)
    pick(x, b("factor1_select"), g, FALSE); press(x, b("assign_metadata")) }
}
assign_batches <- function(x, batches) {
  set(x, b("main_tabs"), "Assign Metadata")
  for (k in unique(batches)) { pick(x, b("selected_runs"), names(batches)[batches == k]); set(x, b("batch_value"), as.character(k)); press(x, b("assign_batch")) }
}
contrast <- function(x) { set(x, b("main_tabs"), "Contrasts"); pick(x, b("contrast_group1"), "KO", FALSE); pick(x, b("contrast_group2"), "WT", FALSE); press(x, b("add_contrast")) }
formula_tab <- function(x, f) { set(x, b("main_tabs"), "Formula"); set(x, b("formula_string"), f) }
qc_norm <- function(x) {
  run <- function(n, ...) h[[sprintf("e2e_run_%s_%s", prefix, n)]](x$d, ...)
  if (omic == "proteomics") { run("protein_qc", timeout = LONG); until(x, "quality_control"); run("normalization_export", timeout = 600000L) }
  else if (omic == "transcriptomics") {
    tab(x, "qc"); h$e2e_click_testid(x$d, "trx-qc-apply-filter", timeout = LONG); h$e2e_wait_for_r6_state(x$d, omic, "trx_expression_filtered", timeout = LONG)
    set(x, id("qc", "trx_qc_tabs"), "Finalize QC"); press(x, id("qc", "s4_finalize-finalize_qc")); until(x, "quality_control")
    tab(x, "norm"); h$e2e_click_testid(x$d, "trx-norm-run", timeout = LONG)
  } else { run("qc_finalize", timeout = LONG); until(x, "quality_control"); run("normalization_export", timeout = 600000L) }
  until(x, "normalization", 10)
}
snapshot <- function(x, label) {      # every small text table of the analysis, and where the formula is written
  base <- x$paths$base_dir; all <- list.files(base, recursive = TRUE, full.names = TRUE)
  keep <- all[grepl("[.](tsv|txt|tab|csv|ini|json|yaml|yml)$", all) & file.size(all) < 3e6]
  dir <- file.path(out, "files", label); dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  da <- keep[grepl("da_|/de_|study_param|design_matrix|contrast_strings|config[.]ini|column_mapping|manifest", keep)]
  for (f in da) { to <- file.path(dir, gsub("[/ ]", "__", sub(paste0(base, "/"), "", f, fixed = TRUE))); file.copy(f, to, overwrite = TRUE) }
  hits <- unlist(lapply(keep, function(f) { l <- tryCatch(readLines(f, warn = FALSE), error = function(e) character()); k <- grep("~ *0|formula", l, useBytes = TRUE); if (length(k)) sprintf("%s:%d: %s", sub(paste0(base, "/"), "", f, fixed = TRUE), k, substr(trimws(l[k]), 1, 200)) }))
  rec(paste("where the project's text files name the formula:", label), lines = as.list(utils::head(hits, 60)))
}
run_da <- function(x, label) {
  da_tab(x)
  box <- id("da", "formula_string")
  rec(paste(label, "- formula box before the run"), box = value(x, box))
  h$e2e_click_da_run(x$d, omic, timeout = 60000L)
  if (omic == "proteomics") try(h$e2e_click_optional_input_id(x$d, id("da", "acknowledge_qvalue_warning"), timeout = 5000L), silent = TRUE)
  say(x, paste(label, "- after Run"), shot = TRUE, wait = 240000, duration = 3000)
  f <- tryCatch(x$d$get_download(id("da", "download_da_results")), error = function(e) NULL)
  if (!is.null(f) && length(f) && file.exists(f)) { dir.create(file.path(out, "downloads"), showWarnings = FALSE); file.copy(f, file.path(out, "downloads", paste0(gsub("[^A-Za-z0-9]+", "_", label), "__", basename(f))), overwrite = TRUE) }
  rec(paste(label, "- formula box after the run"), box = value(x, box))
  snapshot(x, gsub("[^A-Za-z0-9]+", "_", label))
}
report <- function(x, label) {
  tab(x, if (omic == "proteomics") "session_summary" else "summary")
  set(x, id("summary", "experiment_label"), x$label); set(x, id("summary", "description"), "check")
  for (k in c("save_workflow_args", "copy_publication", "generate_report")) { h$e2e_click_summary_action(x$d, omic, k); say(x, paste(label, "-", k), wait = 480000, duration = 3000) }
  docs <- list.files(x$paths$base_dir, pattern = "[.](docx|html)$", recursive = TRUE, full.names = TRUE)
  for (f in docs) { t <- file.path(out, paste0("report-", label, "-", basename(f), ".txt")); system2("pandoc", c(shQuote(f), "-t", "plain", "--wrap=none", "-o", shQuote(t)), stdout = FALSE, stderr = FALSE)
    if (file.exists(t)) { l <- readLines(t, warn = FALSE); rec(paste("the report on the formula:", basename(f)), lines = as.list(substr(l[grepl("~ ?0|formula|batch", l, ignore.case = TRUE)], 1, 400))) } }
  if (!length(docs)) rec("no report file was written")
  snapshot(x, paste0(label, "_summary"))
}
import_folder <- function(x, dir, label) {
  design_tab(x); press(x, id("design", "show_import_modal"))
  set(x, id("design", if (omic == "proteomics") "import_dir_text" else "import_dir"), dir)
  Sys.sleep(1); press(x, id("design", "confirm_import"), 120000L); say(x, paste(label, "- after Import"), shot = TRUE, wait = 120000, duration = 2000)
  answer_resave(x); status(x, paste(label, "- state after the import"))
}
source(file.path("tests", "ux-verify-c", "cases.R"), local = FALSE)
started <- Sys.time()
fun <- get(paste0("case_", case))
tryCatch(fun(), error = function(e) rec("CASE STOPPED", error = conditionMessage(e)))
rec("finished", minutes = round(as.numeric(difftime(Sys.time(), started, units = "mins")), 1))
