# UX audit, independent check (test tooling only, throwaway branch). From the package root, package installed:
#   Rscript tests/ux-verify/verify.R <inproc|managed> <scenario> [<scenario> ...]
# inproc = run_app() in one R process; managed = the plain "process" launcher the desktop app uses (its steps on workers).
arguments <- commandArgs(trailingOnly = TRUE)
mode <- arguments[[1L]]; scenarios <- arguments[-1L]
stopifnot(mode %in% c("inproc", "managed"), length(scenarios) > 0L)
out <- file.path("ux-verify-out", paste0(mode, "-", scenarios[[1L]])); dir.create(out, recursive = TRUE, showWarnings = FALSE); out <- normalizePath(out)
Sys.setenv(MULTISCHOLAR_E2E_ARTIFACT_DIR = file.path(tempdir(), "failure-artifacts"))
suppressMessages(library(MultiScholaR)); package <- normalizePath(".")
h <- new.env(parent = asNamespace("MultiScholaR"))
for (file in c("helper-e2e-manifest.R", "helper-e2e-browser.R", "helper-gui-entry.R")) sys.source(file.path("tests", "testthat", file), envir = h)
for (file in c("capture.R", "journeys.R")) sys.source(file.path("tests", "ux-verify", file), envir = globalenv())
manifest <- h$read_e2e_manifest(); T_ <- 240000L

js <- r"---((function(){
 if(!window.__vN){window.__vN=[];window.__vO=new MutationObserver(function(ms){ms.forEach(function(m){m.addedNodes.forEach(function(n){if(n.nodeType!==1)return;
  var q=(n.matches&&n.matches('.shiny-notification'))?[n]:Array.from(n.querySelectorAll?n.querySelectorAll('.shiny-notification'):[]);
  q.forEach(function(x){(window.__vA=window.__vA||[]).push((x.innerText||'').replace(/\s+/g,' ').trim());window.__vN.push({at:new Date().toISOString().slice(11,19),cls:x.className.replace('shiny-notification','').trim(),text:(x.innerText||'').replace(/\s+/g,' ').trim()});});});});});window.__vO.observe(document.body,{childList:true,subtree:true});}
 var notes=window.__vN; window.__vN=[];
 var vis=function(e){try{return e.checkVisibility();}catch(x){return !!e.offsetParent;}};
 return JSON.stringify({text:document.body.innerText, notes:notes, open:Array.from(document.querySelectorAll('.shiny-notification')).map(function(x){return x.className+' | '+x.innerText.replace(/\s+/g,' ');}),
  disconnected:!!document.getElementById('shiny-disconnected-overlay')||!!(window.Shiny&&Shiny.shinyapp&&Shiny.shinyapp.isConnected&&!Shiny.shinyapp.isConnected()),
  busy:document.documentElement.classList.contains('shiny-busy'),
  errors:Array.from(document.querySelectorAll('.shiny-output-error')).filter(vis).map(function(x){return x.id+': '+x.innerText;}),
  widgets:Array.from(document.querySelectorAll('.html-widget')).filter(vis).map(function(x){return x.id+' '+x.children.length;}),
  images:Array.from(document.querySelectorAll('.shiny-plot-output img')).filter(vis).map(function(x){return x.closest('.shiny-plot-output').id+' '+x.naturalWidth+'x'+x.naturalHeight;}),
  selects:Array.from(document.querySelectorAll('select')).filter(function(s){return vis(s)||(s.selectize&&vis(s.selectize.$wrapper[0]));}).map(function(s){return s.id+'='+(s.selectize?s.selectize.getValue():s.value);})});})())---"

.n <- 0L; .log <- list()
look <- function(x, label, png = TRUE) {
  .n <<- .n + 1L
  s <- tryCatch(jsonlite::fromJSON(x$driver$get_js(js, timeout = 15000), simplifyVector = FALSE), error = function(e) list(failed = conditionMessage(e)))
  s$label <- label; s$scenario <- x$scenario; s$time <- format(Sys.time(), "%H:%M:%S")
  file <- sprintf("%s-%02d-%s", x$scenario, .n, gsub("[^A-Za-z0-9]+", "_", label))
  if (png) tryCatch(x$driver$get_screenshot(file.path(out, paste0(file, ".png")), selector = "viewport"), error = function(e) cat("no picture:", conditionMessage(e), "\n"))
  writeLines(jsonlite::toJSON(s, auto_unbox = TRUE, null = "null", pretty = TRUE), file.path(out, paste0(file, ".json")))
  cat("LOOK", file, "disconnected:", s$disconnected, "notes:", paste(vapply(s$notes, function(n) paste0("[", n$cls, "] ", n$text), ""), collapse = " || "), "errors:", paste(unlist(s$errors), collapse = " || "), "\n")
  invisible(s)
}
fact <- function(x, name, value) { .log[[length(.log) + 1L]] <<- list(scenario = x$scenario, name = name, value = value)
  cat("FACT", x$scenario, name, "=", paste(utils::capture.output(utils::str(value, vec.len = 40, nchar.max = 1000)), collapse = " | "), "\n")
  jsonlite::write_json(.log, file.path(out, "facts.json"), auto_unbox = TRUE, null = "null", pretty = TRUE) }
idle <- function(x, duration = 2500, timeout = 60000) uxIdle(x$driver, duration = duration, timeout = timeout)
wait_note <- function(x, pattern, timeout = 120) {
  end <- Sys.time() + timeout
  repeat { all <- tryCatch(unlist(x$driver$get_js("window.__vA||[]", timeout = 15000)), error = function(e) character()); if (any(grepl(pattern, all, perl = TRUE))) return(invisible(TRUE)); if (Sys.time() > end) { cat("no notice matched", pattern, "\n"); return(invisible(FALSE)) }; Sys.sleep(1) }
}
clear_notes <- function(x) x$driver$get_js("(function(){window.__vA=[];return true;})()")
status <- function(x, omic) tryCatch({ d <- h$e2e_state_digest(x$driver, timeout = 15000); d }, error = function(e) conditionMessage(e))

start <- function(x) {
  port <- httpuv::randomPort(); x$port <- port; root <- tempfile("vapp-"); dir.create(root)
  options_ <- "warn = 1, shiny.testmode = TRUE, multischolar.test_mode = TRUE"
  body <- if (mode == "managed") sprintf("options(multischolar.workflow_launcher = 'process'); MultiScholaR:::launchWorkflowApplication('%s', mode = 'gui', port = %d)", root, port) else
    sprintf("shiny::runApp(MultiScholaR::run_app(test_mode = TRUE), host = '127.0.0.1', port = %d, launch.browser = FALSE)", port)
  expr <- sprintf(".libPaths(c(%s)); options(%s); suppressMessages(library(MultiScholaR)); %s", paste(sprintf("'%s'", .libPaths()), collapse = ", "), options_, body)
  x$applog <- file.path(out, sprintf("%s-app%d.log", x$scenario, (x$starts %||% 0L) + 1L)); x$starts <- (x$starts %||% 0L) + 1L
  x$process <- processx::process$new(file.path(R.home("bin"), "Rscript"), c("--vanilla", "-e", expr), stdout = x$applog, stderr = "2>&1", cleanup = TRUE, cleanup_tree = TRUE,
    env = c("current", MULTISCHOLAR_TEST_MODE = "1"))
  url <- sprintf("http://127.0.0.1:%d", port); ok <- FALSE
  for (i in 1:180) { if (!x$process$is_alive()) break
    ok <- isTRUE(tryCatch(curl::curl_fetch_memory(url, handle = curl::new_handle(timeout = 5))$status_code == 200L, error = function(e) FALSE)); if (ok) break; Sys.sleep(1) }
  if (!ok) stop("the app did not answer; log: ", paste(utils::tail(readLines(x$applog, warn = FALSE), 15), collapse = " / "))
  for (attempt in 1:3) { x$driver <- tryCatch(shinytest2::AppDriver$new(url, name = x$scenario, timeout = 60000L, load_timeout = 180000L, width = 1440L, height = 1000L), error = function(e) { cat("driver:", conditionMessage(e), "\n"); Sys.sleep(15); NULL }); if (!is.null(x$driver)) break }
  if (is.null(x$driver)) stop("no browser")
  look(x, "started", png = FALSE)
}
finish <- function(x) { tryCatch(x$driver$stop(), error = function(e) NULL); tryCatch(x$process$kill_tree(), error = function(e) NULL); x$driver <- NULL }
context <- function(scenario) { x <- new.env(); x$scenario <- scenario; x$label <- paste0("v_", scenario); x$project_root <- file.path(tempdir(), paste0("p-", scenario)); dir.create(x$project_root); x$project_root <- normalizePath(x$project_root); x }
base_dir <- function(x) h$e2e_project_base_dir(x$project_root, x$label)

# every text in the project's files (text, rds, xlsx, html) that matches a pattern: file, first matching line
grep_project <- function(x, pattern, max_hits = 40L) {
  files <- list.files(x$project_root, recursive = TRUE, full.names = TRUE, all.files = TRUE); files <- files[file.size(files) < 3e7]
  hits <- list()
  for (f in files) {
    ext <- tolower(tools::file_ext(f)); text <- character()
    if (ext %in% c("tsv", "tab", "txt", "csv", "json", "ini", "html", "htm", "rmd", "md", "log")) text <- tryCatch(readLines(f, warn = FALSE), error = function(e) character())
    if (ext == "rds") text <- tryCatch({ v <- readRDS(f); as.character(unlist(rapply(if (is.list(v)) v else list(v), function(z) if (is.character(z)) z else NULL, how = "unlist"))) }, error = function(e) character())
    if (ext == "xlsx") text <- tryCatch(unlist(lapply(openxlsx::getSheetNames(f), function(s) unlist(openxlsx::read.xlsx(f, s, colNames = FALSE)))), error = function(e) character())
    m <- unique(grep(pattern, text, value = TRUE, perl = TRUE)); if (length(m)) hits[[sub(x$project_root, "", f, fixed = TRUE)]] <- substr(utils::head(m, 6L), 1L, 300L)
    if (length(hits) >= max_hits) break
  }
  hits
}
project_files <- function(x, pattern = ".") grep(pattern, list.files(x$project_root, recursive = TRUE, all.files = TRUE), value = TRUE)
write_table <- function(d, name) { f <- file.path(tempfile("in-")); dir.create(f); f <- file.path(f, name); utils::write.table(d, f, sep = "\t", quote = FALSE, row.names = FALSE); f }
stages_of <- function(lane) switch(lane$omic_type, proteomics = uxProtStages(lane), transcriptomics = uxTrxStages(lane), uxFeatureStages(lane))
press_id <- function(x, id, wait = 60000L) { x$driver$get_js(sprintf("(function(){var e=document.getElementById(%s);if(!e){return false;}e.click();return true;})()", jsonlite::toJSON(id, auto_unbox = TRUE))) }
text_of <- function(x, id) x$driver$get_js(sprintf("(function(){var e=document.getElementById(%s);return e?e.innerText:null;})()", jsonlite::toJSON(id, auto_unbox = TRUE)))
options_of <- function(x, id) tryCatch(unlist(h$e2e_selectize_option_values(x$driver, id, timeout = 30000L)), error = function(e) conditionMessage(e))

# the Summary tab with the package's own report template
summary_tail <- function(x, omic, prefix) {
  d <- x$driver
  h$e2e_switch_workflow_tab(d, omic, "summary", timeout = T_)
  h$e2e_set_input_and_idle(d, h$e2e_input_id(omic, "summary", "experiment_label"), x$label, timeout = T_)
  h$e2e_set_input_and_idle(d, h$e2e_input_id(omic, "summary", "description"), "verification", timeout = T_)
  for (button in c("save-args", "copy-publication", "generate-report")) {
    tryCatch(h$e2e_click_testid(d, paste0(prefix, "-summary-", button), timeout = 600000L), error = function(e) fact(x, paste("press failed", button), conditionMessage(e)))
    Sys.sleep(5); idle(x, 4000, 300000); if (mode == "managed") Sys.sleep(15)
    if (button == "generate-report") { end <- Sys.time() + 300; while (Sys.time() < end && !length(project_files(x, "[.]html$"))) Sys.sleep(3); Sys.sleep(5) }
    look(x, paste("summary", button))
  }
  reports <- project_files(x, "[.]html$"); fact(x, "reports", reports)
  for (r in grep("(?i)report|_SI|summary", reports, value = TRUE, perl = TRUE)) file.copy(file.path(x$project_root, r), file.path(out, paste0(x$scenario, "-", basename(r))), overwrite = TRUE)
}

# ---- transcriptomics --------------------------------------------------------------------------------------------------
trx <- function(step, input) h$e2e_input_id("transcriptomics", step, input)
trx_lane <- manifest[["trx_screen"]]
trx_tail <- function(x, st, report = TRUE) {
  d <- x$driver
  st$qc(x); st$norm(x); look(x, "normalised"); st$da(x); idle(x); look(x, "DE done")
  if (!report) return(invisible())
  summary_tail(x, "transcriptomics", "trx")
}
S <- list()
S$trx_badfile <- function(x) {
  st <- stages_of(trx_lane); start(x); d <- x$driver; st$setup(x)
  h$e2e_upload_file(d, trx("import", "assay1_file_std"), h$e2e_lane_seed_path(trx_lane)); idle(x); look(x, "good file chosen")
  bad <- file.path(tempdir(), "second_experiment.txt"); writeBin(as.raw(c(0x50, 0x4b, 3, 4, sample(0:255, 4000, TRUE), 0x0a, 0xff, 0xfe)), bad)
  h$e2e_upload_file(d, trx("import", "assay1_file_std"), bad); Sys.sleep(1); look(x, "unreadable file chosen, at once"); idle(x); Sys.sleep(7); look(x, "unreadable file chosen, 7 s later")
  h$e2e_click_testid(d, "trx-import-process", timeout = T_); Sys.sleep(2); idle(x); look(x, "process pressed")
  fact(x, "digest after process", status(x)$workflows %||% status(x))
  st$design(x); idle(x)
  src <- project_files(x, "import_sources/"); fact(x, "import_sources", src)
  fact(x, "source file bytes equal bad file", vapply(src, function(f) identical(unname(tools::md5sum(file.path(x$project_root, f))), unname(tools::md5sum(bad))), logical(1)))
  tab <- project_files(x, "data_cln_.*tab$"); fact(x, "data in project", lapply(tab, function(f) dim(utils::read.delim(file.path(x$project_root, f)))))
  st$qc(x); st$norm(x); st$da(x); fact(x, "names recorded (0.txt is the unreadable file, 0.tsv the good one)", grep_project(x, "\\b0\\.(txt|tsv)\\b"))
}
S$trx_noname <- function(x) {
  st <- stages_of(trx_lane); start(x); d <- x$driver; st$setup(x)
  t <- utils::read.delim(h$e2e_lane_seed_path(trx_lane), check.names = FALSE); first <- names(t)[[3L]]; t$GeneName <- NULL; f <- write_table(t, "counts_no_names.tsv")
  fact(x, "samples in the file", names(t)[-1L]); fact(x, "first sample", first)
  h$e2e_upload_file(d, trx("import", "assay1_file_std"), f); idle(x); s <- look(x, "file without gene names chosen")
  fact(x, "selected columns", s$selects); fact(x, "page text", regmatches(s$text, gregexpr("(?i)(samples?:? *[0-9]+[^\n]*|validation[^\n]*|detected format[^\n]*|gene name column[^\n]*|OK[^\n]*)", s$text, perl = TRUE))[[1L]])
  h$e2e_click_testid(d, "trx-import-process", timeout = T_); h$e2e_wait_for_step_status(d, "transcriptomics", "setup_import", "complete", timeout = T_); idle(x); look(x, "imported")
  h$e2e_switch_workflow_tab(d, "transcriptomics", "design", timeout = T_); h$e2e_set_input_and_idle(d, trx("design", "builder-main_tabs"), "Assign Metadata", timeout = T_)
  runs <- options_of(x, trx("design", "builder-selected_runs")); fact(x, "samples offered on the design page", runs); look(x, "design page samples")
  tryCatch({ st$design(x); trx_tail(x, st, report = FALSE); f <- project_files(x, "(DE|de|DA|da)_.*(tsv|csv|xlsx)$"); fact(x, "result files", f); g <- grep(first, unlist(lapply(project_files(x, "[.](tsv|csv|tab)$"), function(p) readLines(file.path(x$project_root, p), n = 1L, warn = FALSE))), value = TRUE); fact(x, "header lines that name the lost sample", substr(g, 1, 300)) }, error = function(e) fact(x, "later steps stopped", conditionMessage(e)))
}
S$trx_noname_workaround <- function(x) {
  st <- stages_of(trx_lane); start(x); d <- x$driver; st$setup(x)
  t <- utils::read.delim(h$e2e_lane_seed_path(trx_lane), check.names = FALSE); t$GeneName <- NULL; f <- write_table(t, "counts_no_names.tsv")
  h$e2e_upload_file(d, trx("import", "assay1_file_std"), f); idle(x)
  h$e2e_set_input_and_idle(d, trx("import", "annotation_col"), names(t)[[1L]], timeout = T_); look(x, "gene name column set to the ID column")
  h$e2e_click_testid(d, "trx-import-process", timeout = T_); Sys.sleep(3); idle(x); s <- look(x, "processed")
  h$e2e_switch_workflow_tab(d, "transcriptomics", "design", timeout = T_); tryCatch(h$e2e_set_input_and_idle(d, trx("design", "builder-main_tabs"), "Assign Metadata", timeout = T_), error = function(e) NULL)
  fact(x, "samples offered on the design page", options_of(x, trx("design", "builder-selected_runs"))); look(x, "design page samples")
}
S$trx_formula <- function(x) {
  st <- stages_of(trx_lane); start(x); d <- x$driver; st$setup(x); st$import(x); b <- function(i) trx("design", paste0("builder-", i))
  design <- h$e2e_read_lane_design(trx_lane); groups <- unlist(trx_lane$groups)
  h$e2e_switch_workflow_tab(d, "transcriptomics", "design", timeout = T_)
  h$e2e_set_input_and_idle(d, b("main_tabs"), "Factors", timeout = T_)
  for (g in groups) { h$e2e_set_input_and_idle(d, b("new_factor"), g, timeout = T_); h$e2e_click_input_id(d, b("add_factor"), timeout = T_) }
  h$e2e_set_input_and_idle(d, b("main_tabs"), "Assign Metadata", timeout = T_); av <- h$e2e_selectize_option_values(d, b("selected_runs"), timeout = T_)
  pick <- function(runs) h$e2e_set_selectize_values(d, b("selected_runs"), h$e2e_match_available_values(runs, av), timeout = T_)
  for (g in groups) { pick(design$sample[design$group == g]); h$e2e_set_selectize_values(d, b("factor1_select"), g, timeout = T_, multiple = FALSE); h$e2e_click_input_id(d, b("assign_metadata"), timeout = T_) }
  # two batches crossed with the groups: replicates _r1 and _r2
  for (k in 1:2) { pick(grep(sprintf("_r%d$", k), design$sample, value = TRUE)); h$e2e_set_input_and_idle(d, b("batch_value"), paste0("B", k), timeout = T_); h$e2e_click_input_id(d, b("assign_batch"), timeout = T_) }
  look(x, "groups and batches assigned")
  h$e2e_set_input_and_idle(d, b("main_tabs"), "Contrasts", timeout = T_)
  h$e2e_set_selectize_values(d, b("contrast_group1"), groups[[2L]], timeout = T_, multiple = FALSE); h$e2e_set_selectize_values(d, b("contrast_group2"), groups[[1L]], timeout = T_, multiple = FALSE); h$e2e_click_input_id(d, b("add_contrast"), timeout = T_)
  h$e2e_set_input(d, b("formula_string"), "~ 0 + group + batch", timeout = 30000L); idle(x)
  tryCatch(h$e2e_set_input_and_idle(d, b("main_tabs"), "Formula", timeout = 20000L), error = function(e) NULL); look(x, "formula typed")
  h$e2e_click_input_id(d, b("save_results"), timeout = T_); h$e2e_wait_for_step_status(d, "transcriptomics", "design_matrix", "complete", timeout = T_); idle(x); look(x, "design saved")
  trx_tail(x, st)
  fact(x, "typed formula found in", grep_project(x, "group *\\+ *batch")); fact(x, "model lines", grep_project(x, "(?i)(model formula|~ *0 *\\+ *group *(\\)|$|[^+ ]))", 25L))
}

# ---- metabolomics and lipidomics: a table of 60 features, 4 internal standards, 12 samples -----------------------------
feature_table <- function(annotated = TRUE, lipid = FALSE) {
  set.seed(4); runs <- c(paste0("KO_", 1:6), paste0("WT_", 1:6)); n <- 60L; m <- matrix(rnorm(n * 12, 20, .3) + rep(rnorm(n, 0, 2), 12), n); m[1:12, 1:6] <- m[1:12, 1:6] + 2
  i <- matrix(rnorm(4 * 12, 22, .1), 4); v <- round(2^rbind(m, i), 1); colnames(v) <- runs
  id <- c(sprintf("M%03d", 1:n), paste0("ITSD_", 1:4)); d <- data.frame(Feature.Name = id, check.names = FALSE); if (annotated) d$Compound <- c(sprintf("Compound %03d", 1:n), paste0("ITSD standard ", 1:4)); cbind(d, as.data.frame(v)) }
feature_scenario <- function(omic, method, annotated, design = "typed", then = c("figures", "load", "reopen")) function(x) {
  prefix <- if (omic == "metabolomics") "metab" else "lipid"; id <- function(step, input) h$e2e_input_id(omic, step, input)
  lane <- list(omic_type = omic, assays = list("Assay1"), import_tool = "custom", expected_contrasts = list("KO_vs_WT"), groups = list("WT", "KO"), report_template = paste0(omic, "_report.rmd"))
  tab <- feature_table(annotated); runs <- grep("^(KO|WT)_", names(tab), value = TRUE); file <- write_table(tab, "features.tsv")
  h$e2e_read_lane_design <- function(lane, ...) data.frame(sample = runs, group = sub("_.*", "", runs))
  st <- stages_of(lane); start(x); d <- x$driver; st$setup(x)
  h$e2e_set_input_and_idle(d, id("import", "assay1_name"), "Assay1"); h$e2e_set_input_and_idle(d, id("import", "vendor_format"), "custom"); h$e2e_upload_file(d, id("import", "assay1_file_std"), file); idle(x)
  h$e2e_set_input_and_idle(d, id("import", paste0(if (prefix == "metab") "metabolite" else "lipid", "_id_col_custom")), "Feature.Name")
  h$e2e_set_input_and_idle(d, id("import", "annotation_col_custom"), if (annotated) "Compound" else ""); h$e2e_set_input_and_idle(d, id("import", "sample_cols_pattern"), "^(WT|KO)_"); h$e2e_set_input_and_idle(d, id("import", "is_pattern"), "^ITSD"); tryCatch(h$e2e_set_input_and_idle(d, id("import", "sanitize_names"), FALSE), error = function(e) NULL)
  look(x, "import filled"); h$e2e_click_process_import(d, omic); h$e2e_wait_for_step_status(d, omic, "setup_import", "complete", timeout = T_)
  st$design(x); st$qc(x)
  h$e2e_switch_workflow_tab(d, omic, "norm", timeout = T_); idle(x); h$e2e_set_input_and_idle(d, id("norm", "norm_qc_tabs"), "ITSD Selection", timeout = 20000L); idle(x); look(x, "internal standard tables")
  h$e2e_set_input_and_idle(d, id("norm", "norm_method"), method, timeout = T_); s <- look(x, "normalisation settings", png = FALSE); fact(x, "settings", s$selects)
  fact(x, "itsd ticked", d$get_js(sprintf("document.getElementById('%s').checked", id("norm", "apply_itsd"))))
  h$e2e_click_testid(d, paste0(prefix, "-norm-run"), timeout = 600000L); Sys.sleep(1); look(x, "normalisation running"); wait_note(x, "(?i)pipeline complete|error|not finished", 300); idle(x, 2000, 300000); look(x, "normalisation done"); Sys.sleep(8); look(x, "normalisation done, 8 s later")
  h$e2e_set_input_and_idle(d, id("norm", "norm_qc_tabs"), "Log", timeout = 20000L); idle(x); s <- look(x, "normalisation log", png = FALSE); fact(x, "log", grep("(?i)standard|ITSD|between-sample|RUV", strsplit(s$text, "\n")[[1L]], value = TRUE, perl = TRUE))
  h$e2e_set_input_and_idle(d, id("norm", "norm_qc_tabs"), "Correlation Filtering", timeout = T_); h$e2e_click_input_id(d, id("norm", "skip_correlation_filter"), timeout = T_); h$e2e_click_norm_export(d, omic); h$e2e_wait_for_step_status(d, omic, "normalization", "complete", timeout = 300000L)
  figures <- function(tag) {
    clear_notes(x); st$da(x); wait_note(x, "(?i)saved to disk|could not|not saved", 90); idle(x, 3000); look(x, paste(tag, "DA done"))
    a <- options_of(x, id("da", "volcano_assay")); fact(x, paste(tag, "assay choices"), a)
    tryCatch({ h$e2e_set_selectize_values(d, id("da", "volcano_assay"), "Assay1", timeout = 30000L, multiple = FALSE) }, error = function(e) d$get_js(sprintf("(function(){var e=document.getElementById('%s');if(e.selectize){e.selectize.setValue('Assay1');}else{e.value='Assay1';$(e).trigger('change');}return true;})()", id("da", "volcano_assay"))))
    idle(x, 4000); s <- look(x, paste(tag, "interactive volcano one assay")); fact(x, paste(tag, "volcano"), list(widgets = s$widgets, errors = s$errors, message = grepl("Could not generate", s$text)))
    tabs <- d$get_js(sprintf("(function(){var t=Array.from(document.querySelectorAll('a[data-value]')).filter(function(e){return e.innerText.trim()==='Heatmap'&&e.checkVisibility();})[0];if(!t){return false;}t.click();return true;})()")); idle(x, 4000)
    s <- look(x, paste(tag, "heatmap")); fact(x, paste(tag, "heatmap"), list(images = s$images, errors = s$errors)); fact(x, paste(tag, "figure files"), project_files(x, "(?i)(heatmap|glimma|volcano).*(png|pdf|html)$"))
  }
  if ("figures" %in% then) figures("first")
  if ("summary" %in% then) { summary_tail(x, omic, prefix); fact(x, "standards in the files", grep_project(x, "(?i)internal[- ]standard|ITSD", 25L)); h$e2e_switch_workflow_tab(d, omic, "de", timeout = T_) }
  if ("load" %in% then) {
    before <- unlist(options_of(x, id("da", "volcano_contrast")))
    press_id(x, NULL %||% d$get_js(sprintf("(function(){var e=document.querySelector('[data-testid=\"%s-da-load-session\"]');var b=e&&(e.matches('button')?e:e.querySelector('button'));return b?b.id:'';})()", prefix)))
    for (s in c(3, 5, 10, 20)) { Sys.sleep(s); look(x, paste("load session pressed on a finished analysis, +", s, "s"), png = s %in% c(5, 20)) }
    fact(x, "app process alive", x$process$is_alive()); fact(x, "log tail", utils::tail(readLines(x$applog, warn = FALSE), 25L))
    fact(x, "page answers after load", tryCatch({ st0 <- h$e2e_state_digest(d, timeout = 20000L); "digest answered" }, error = function(e) conditionMessage(e)))
  }
  if ("reopen" %in% then) {
    finish(x); start(x); d <- x$driver
    h$e2e_wait_for_selector(d, paste0("tile-", omic), timeout = 60000L); h$e2e_click_testid(d, paste0("tile-", omic)); h$e2e_click_testid(d, "btn-start-analysis"); h$e2e_set_input(d, "experiment_label", x$label); h$e2e_set_input(d, "project_dir", x$project_root); h$e2e_click_testid(d, "btn-confirm-setup"); idle(x); look(x, "reopen dialog")
    tryCatch(h$e2e_click_testid(d, "btn-reuse-project", timeout = 60000L), error = function(e) fact(x, "reuse", conditionMessage(e))); idle(x, 4000, 120000); look(x, "reopened")
    fact(x, "digest reopened", status(x)); tryCatch({ st$da(x); idle(x, 3000) ; look(x, "reopened DA done")
      d$get_js(sprintf("(function(){var e=document.getElementById('%s');if(e.selectize){e.selectize.setValue('Assay1');}else{e.value='Assay1';$(e).trigger('change');}return true;})()", id("da", "volcano_assay"))); idle(x, 4000); s <- look(x, "reopened interactive volcano"); fact(x, "reopened volcano", list(widgets = s$widgets, message = grepl("Could not generate", s$text)))
      d$get_js("(function(){var t=Array.from(document.querySelectorAll('a[data-value]')).filter(function(e){return e.innerText.trim()==='Heatmap'&&e.checkVisibility();})[0];if(!t){return false;}t.click();return true;})()"); idle(x, 4000); s <- look(x, "reopened heatmap"); fact(x, "reopened heatmap", list(images = s$images, errors = s$errors)) }, error = function(e) fact(x, "reopened: stopped", conditionMessage(e)))
  }
}
S$metab_default <- feature_scenario("metabolomics", "cyclicloess", TRUE, then = c("figures", "summary", "load", "reopen"))
S$metab_none_noannotation <- feature_scenario("metabolomics", "none", FALSE, then = c("figures", "summary", "load"))
S$lipid_default <- feature_scenario("lipidomics", "cyclicloess", TRUE)
S$lipid_none <- feature_scenario("lipidomics", "none", TRUE, then = c("figures", "load"))

# ---- proteomics --------------------------------------------------------------------------------------------------------
prot <- function(step, input) h$e2e_input_id("proteomics", step, input)
prot_import <- function(x, lane, path) { d <- x$driver
  h$e2e_upload_file(d, prot("import", "search_results_standard"), path); h$e2e_upload_file(d, prot("import", "fasta_file_standard"), normalizePath(file.path("tests/testdata/e2e", lane$fixture_dir, lane$fasta_file)))
  h$e2e_set_input(d, prot("import", "format_override"), lane$import_tool); idle(x); look(x, "file chosen"); clear_notes(x); h$e2e_click_process_import(d, "proteomics"); wait_note(x, "(?i)import.*(complete|stopped|fail|success|error)|(stopped|fail)", 90); idle(x, 3000, 60000); look(x, "processed") }
S$lfq_peptide <- function(x) {
  lane <- manifest[["prot_lfq_fragpipe"]]; st <- stages_of(lane); start(x); st$setup(x)
  p <- utils::read.delim(h$e2e_lane_seed_path(lane), check.names = FALSE); q <- p[rep(seq_len(nrow(p)), each = 3L), ]; q <- cbind(`Peptide Sequence` = paste0("PEPT", vapply(seq_len(nrow(q)), function(i) paste(sample(LETTERS[c(1, 4, 5, 7, 11)], 6, TRUE), collapse = ""), "")), q)
  f <- write_table(q, "combined_peptide.tsv"); fact(x, "peptide file", list(rows = nrow(q), proteins = nrow(p)))
  prot_import(x, lane, f); fact(x, "digest after import", status(x))
  tryCatch({ h$e2e_complete_prot_design_from_manifest(x$driver, lane, timeout = T_); Sys.sleep(1); look(x, "design saved, at once"); Sys.sleep(8); idle(x, 3000); look(x, "design saved, 8 s later") ; fact(x, "digest after design", status(x)) }, error = function(e) { look(x, "design stopped"); fact(x, "design stopped", conditionMessage(e)) })
}
S$lfq_failed_second_import <- function(x) {
  lane <- manifest[["prot_lfq_fragpipe"]]; st <- stages_of(lane); start(x); st$setup(x); st$import(x); st$design(x); look(x, "design done"); d <- x$driver
  f <- write_table(data.frame(a = 1:3, b = letters[1:3]), "notes.tsv"); h$e2e_switch_workflow_tab(d, "proteomics", "setup_import"); prot_import(x, lane, f)
  h$e2e_switch_workflow_tab(d, "proteomics", "design_matrix"); idle(x); look(x, "design page after the failed import"); fact(x, "digest", status(x))
  r <- tryCatch({ h$e2e_run_prot_protein_qc(d, timeout = 60000L); "QC ran" }, error = function(e) conditionMessage(e)); look(x, "QC after the failed import"); fact(x, "QC after the failed import", r)
}
S$tmt_repeat <- function(x) {
  lane <- manifest[["prot_tmt"]]; st <- stages_of(lane); start(x); d <- x$driver; st$setup(x); st$import(x); st$design(x); st$qc(x); look(x, "QC done")
  steps <- h$e2e_prot_protein_qc_steps(d, T_)
  for (s in steps) { h$e2e_set_input_and_idle(d, prot("qc", "protein_qc-protein_filter_tabs"), s$tab, timeout = T_); h$e2e_click_input_id(d, prot("qc", s$action), timeout = T_); Sys.sleep(1.5); look(x, paste("pressed again", s$tab)); Sys.sleep(4); idle(x); look(x, paste("pressed again +6 s", s$tab), png = FALSE) }
}

failed <- 0L
for (name in scenarios) {
  x <- context(name); cat("\n==== SCENARIO", name, mode, format(Sys.time()), "\n")
  tryCatch(R.utils_free <- withCallingHandlers(S[[name]](x), warning = function(w) invokeRestart("muffleWarning")),
    error = function(e) { failed <<- failed + 1L; cat("SCENARIO STOPPED", name, conditionMessage(e), "\n"); fact(x, "SCENARIO STOPPED", conditionMessage(e)); if (!is.null(x$driver)) look(x, "stopped here") },
    expectation = function(e) { failed <<- failed + 1L; cat("SCENARIO STOPPED (expectation)", name, conditionMessage(e), "\n"); fact(x, "SCENARIO STOPPED", conditionMessage(e)); if (!is.null(x$driver)) look(x, "stopped here") })
  finish(x)
  lg <- list.files(out, paste0("^", name, "-app.*log$"), full.names = TRUE); for (l in lg) { t <- readLines(l, warn = FALSE); if (length(t) > 4000L) writeLines(c(utils::head(t, 1500L), "...", utils::tail(t, 2500L)), l) }
}
cat("scenarios stopped:", failed, "\n")
