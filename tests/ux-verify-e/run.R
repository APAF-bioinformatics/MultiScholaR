# UX audit verification runs (test tooling only, throwaway branch). From the package root:
#   MULTISCHOLAR_UX_CAPTURE_DIR=ux-out Rscript tests/ux-verify-e/run.R <case> <lane> [argument]
# Uses the UX capture tool's screenshots (tests/ux-capture) and the browser lanes' helpers. Synthetic fixtures only.
arguments <- c(commandArgs(trailingOnly = TRUE), "", "")
case <- arguments[[1L]]
lane_id <- arguments[[2L]]
argument <- arguments[[3L]]
out <- file.path(Sys.getenv("MULTISCHOLAR_UX_CAPTURE_DIR", "ux-out"), substr(paste(c(case, lane_id, if (nzchar(argument)) argument), collapse = "-"), 1L, 140L))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
out <- normalizePath(out)
Sys.setenv(MULTISCHOLAR_E2E_ARTIFACT_DIR = file.path(out, "failure-artifacts"))
package <- normalizePath(".")
probe_dir <- file.path(tempdir(), "uxve-probe")
dir.create(probe_dir)
probe_dir <- normalizePath(probe_dir)
if (!nzchar(Sys.which("pandoc")) && nzchar(Sys.getenv("CI"))) try(system("sudo apt-get install -y pandoc > /dev/null 2>&1", timeout = 300))

suppressMessages(pkgload::load_all(package, quiet = TRUE, export_all = TRUE, helpers = FALSE))
h <- new.env(parent = asNamespace("MultiScholaR"))
for (file in c("helper-e2e-manifest.R", "helper-e2e-browser.R", "helper-gui-entry.R", "helper-e2e-enrichment-doubles.R")) {
  sys.source(file.path("tests", "testthat", file), envir = h)
}
# an older version's helpers may lack a step: taken from the newer helper file that make_old() puts here
if (file.exists("tests/ux-verify-e/newer-helper.R")) {
  newer <- new.env(parent = h); sys.source("tests/ux-verify-e/newer-helper.R", envir = newer)
  for (name in setdiff(ls(newer), ls(h))) { value <- newer[[name]]; if (is.function(value)) { environment(value) <- h; assign(name, value, envir = h) } }
}
for (file in c("capture.R", "journeys.R")) sys.source(file.path("tests", "ux-capture", file), envir = globalenv())
if (!h$e2e_browser_dependencies_available()) stop("shinytest2, chromote or Chrome is missing: no browser run happened")
uxSizes <- list(c(1440L, 900L), c(1440L, 900L))
uxTimeout <- 300000L
panel <- grepl("panel", argument)
app_tree <- package

h$e2e_launch_spec <- function(launch_surface = "run_app") {
  values <- list(app_root = app_tree, panel = panel, probe_dir = probe_dir, tooling = package)
  launch <- function() {
    setwd(app_root)
    options(warn = 0)
    options(multischolar.test_mode = TRUE)
    if (!panel) options(MultiScholaR.ruv_design_panel = FALSE)
    pkgload::load_all(export_all = FALSE, helpers = FALSE, attach_testthat = FALSE)
    # what this app process runs: its tree's commit and where its namespace was loaded from
    loaded <- normalizePath(getNamespaceInfo("MultiScholaR", "path"))
    cat(system2("git", c("-C", shQuote(loaded), "rev-parse", "HEAD"), stdout = TRUE), loaded, "\n",
      file = file.path(probe_dir, "app-loaded.txt"), append = TRUE)
    doubles <- new.env()
    sys.source(file.path("tests", "testthat", "helper-e2e-enrichment-doubles.R"), envir = doubles)
    utils::assignInNamespace("gost", doubles$fake_gost, "gprofiler2")
    probe <- new.env()
    sys.source(file.path(tooling, "tests", "ux-verify-e", "probe.R"), envir = probe)
    probe$uxveInstallProbe(probe_dir)
    run_app(test_mode = TRUE)
  }
  environment(launch) <- list2env(values, parent = globalenv())
  launch
}
managed <- new.env()
base_new_driver <- h$e2e_new_app_driver
h$e2e_new_app_driver <- function(case_id, ...) {
  driver <- if (identical(managed$on, TRUE)) managed_driver(case_id) else base_new_driver(case_id, ..., width = 1440L, height = 900L)
  .ux$console_seen <- 0L
  # first in every app session: an old project is made only by 6fec0c6c, and every app runs the tree it was given
  if (startsWith(case, "audit-compat") && !identical(managed$on, TRUE)) {
    ran <- utils::tail(readLines(file.path(probe_dir, "app-loaded.txt")), 1L)
    cat("APP-LOADED", case, ran, "\n")
    wanted <- if (identical(case, "audit-compat-make")) Sys.getenv("UXVE_OLD", "6fec0c6c98b3bf8bc99dd74167427e4d1c9d7fdf") else
      sub("^old-tree-", "", basename(app_tree))
    if (!grepl(paste0("^", wanted), ran) || !endsWith(trimws(ran), app_tree)) {
      cat("APP-LOADED MISMATCH: the app is not", wanted, "\n")
      quit(save = "no", status = 1L)
    }
  }
  driver
}
`%||%` <- function(x, y) if (is.null(x)) y else x
started <- Sys.time()
notes <- list()
note <- function(key, value) {
  notes[[length(notes) + 1L]] <<- list(key = key, time = format(Sys.time(), "%H:%M:%S"), value = value)
  jsonlite::write_json(notes, file.path(out, "notes.json"), auto_unbox = TRUE, null = "null", pretty = TRUE)
  cat("NOTE", key, "=>", substr(as.character(jsonlite::toJSON(value, auto_unbox = TRUE, null = "null")), 1L, 1800L), "\n")
}
step <- function(name, code) {
  uxProgress("== %s", name)
  tryCatch({ force(code); TRUE }, error = function(e) {
    note(paste0("SCRIPT-STOPPED:", name), substr(conditionMessage(e), 1L, 1500L))
    FALSE
  })
}
start <- function(x) {
  for (attempt in 1:3) {
    failed <- tryCatch({
      x$driver <- h$e2e_new_app_driver(case_id = paste("uxve", case, sep = "-"), launch_surface = "run_app", timeout = 120000L, load_timeout = 300000L)
      NULL
    }, error = function(e) e)
    if (is.null(failed)) return(invisible())
    if (attempt == 3L || !grepl("debugging port", paste(conditionMessage(failed), conditionMessage(failed$parent %||% failed)))) stop(failed)
    Sys.sleep(20)
  }
}
stop_app <- function(x) {
  parts <- tryCatch(uxLogParts(x$driver), error = function(e) NULL)
  if (!is.null(parts)) {
    browser <- vapply(parts$entries, function(e) paste(e$location[[1L]], e$level[[1L]], e$message[[1L]]), "")
    keep <- grepl("chromote|shinytest2 .*(set|click|wait)", browser) & !grepl("error|warn", browser, ignore.case = TRUE)
    writeLines(c("---- browser ----", browser[!keep], "---- stderr ----", parts$stderr, "---- stdout ----", parts$stdout), file.path(out, "app-log.txt"), useBytes = TRUE)
  }
  tryCatch({ setTimeLimit(elapsed = 60, transient = TRUE); x$driver$stop(); setTimeLimit() }, error = function(e) setTimeLimit())
}
context <- function(label) {
  x <- new.env()
  x$label <- label
  x$project_root <- file.path(tempdir(), paste0(label, "-", sample(1e6, 1L)))
  dir.create(x$project_root, recursive = TRUE)
  x$project_root <- normalizePath(x$project_root)
  x
}
js <- function(x, script) tryCatch(x$driver$get_js(script, timeout = 30000), error = function(e) paste("JS failed:", conditionMessage(e)))
q <- function(text) as.character(jsonlite::toJSON(text, auto_unbox = TRUE))
gone <- function(x) isTRUE(js(x, "!!document.getElementById('msr-disconnect-box')||!!document.getElementById('shiny-disconnected-overlay')"))
settle <- function(x, seconds = 60, quiet = 2000) {
  from <- Sys.time()
  repeat {
    if (gone(x)) break
    if (uxIdle(x$driver, duration = quiet, timeout = 5000)) break
    if (as.numeric(difftime(Sys.time(), from, units = "secs")) > seconds) break
  }
  round(as.numeric(difftime(Sys.time(), from, units = "secs")), 1)
}
shot <- function(x, id, did) uxShot(x$driver, id, did, force = TRUE)
listener <- "(function(){if(window.__ve){return true;}window.__ve={n:[]};var add=function(e){setTimeout(function(){var t=(e.innerText||'').replace(/\\s+/g,' ').trim();if(t){window.__ve.n.push({t:Date.now(),text:t.slice(0,900),kind:(e.className||'').replace('shiny-notification','').trim()});}},60);};new MutationObserver(function(ms){ms.forEach(function(m){m.addedNodes.forEach(function(e){if(e.nodeType!==1){return;}if(e.classList.contains('shiny-notification')){add(e);}else if(e.querySelectorAll){e.querySelectorAll('.shiny-notification').forEach(add);}});});}).observe(document.body,{childList:true,subtree:true});return true;})()"
# presses a control as the browser would (its own click), waits for quiet, and notes every message shown meanwhile
press <- function(x, id, label = id, seconds = 300) {
  js(x, listener)
  from <- js(x, "Date.now()")
  found <- js(x, sprintf("(function(){var e=document.getElementById(%s);if(!e){return JSON.stringify({found:false});}var r={found:true,visible:e.checkVisibility(),disabled:!!e.disabled||e.classList.contains('disabled'),label:(e.innerText||'').trim()};e.click();return JSON.stringify(r);})()", q(id)))
  Sys.sleep(1)
  waited <- settle(x, seconds)
  if (isTRUE(managed$on)) {
    # the worker's steps are over when no working message is shown
    end <- Sys.time() + seconds
    busy <- "Array.from(document.querySelectorAll('.shiny-notification')).filter(function(e){return /Applying [a-z]+ step|\\.\\.\\.|Running|Preparing/.test(e.innerText||'');}).length>0||!!document.querySelector('.shiny-progress-notification,.shiny-progress')"
    while (Sys.time() < end && isTRUE(js(x, busy))) Sys.sleep(1)
    waited <- waited + settle(x, seconds)
  }
  seen <- js(x, sprintf("JSON.stringify({messages:window.__ve.n.filter(function(m){return m.t>=%s;}).map(function(m){return (m.kind?'['+m.kind+'] ':'')+m.text;}),modals:Array.from(document.querySelectorAll('.modal')).filter(function(e){return e.checkVisibility();}).map(function(e){return e.innerText.replace(/\\s+/g,' ').trim();}),gone:!!document.getElementById('msr-disconnect-box')})", format(from, scientific = FALSE, digits = 15)))
  value <- list(control = tryCatch(jsonlite::fromJSON(found), error = function(e) found), seconds = waited, seen = tryCatch(jsonlite::fromJSON(seen, simplifyVector = FALSE), error = function(e) seen))
  note(paste0("PRESS ", label), value)
  invisible(value)
}
set <- function(x, id, value) {
  ok <- tryCatch({ h$e2e_set_input_and_idle(x$driver, id, value, timeout = 60000L); TRUE }, error = function(e) conditionMessage(e))
  settle(x, 60, 1200)
  if (!isTRUE(ok)) note(paste0("SET FAILED ", id), ok)
  invisible(ok)
}
tab <- function(x, tabset, value) {
  ok <- js(x, sprintf("(function(){var t=document.getElementById(%s);var a=t&&t.querySelector('a[data-value='+JSON.stringify(%s)+']');if(!a){return false;}a.click();return true;})()", q(tabset), q(value)))
  if (!isTRUE(ok)) note(paste0("TAB NOT FOUND ", tabset, " ", value), ok)
  settle(x, 90, 1500)
  invisible(ok)
}
text_of <- function(x, id) js(x, sprintf("(function(){var e=document.getElementById(%s);return e?(e.innerText||e.textContent||'').replace(/\\s+/g,' ').trim().slice(0,1500):null;})()", q(id)))
visible_alerts <- function(x) js(x, "JSON.stringify(Array.from(document.querySelectorAll('.alert, .shiny-output-error, .help-block.text-warning')).filter(function(e){return e.checkVisibility();}).map(function(e){return (e.innerText||'').replace(/\\s+/g,' ').trim().slice(0,700);}))")
probes <- 0L
probe <- function(x, label) {
  probes <<- probes + 1L
  name <- sprintf("%02d-%s", probes, label)
  answer <- file.path(probe_dir, paste0("answer-", name, ".json"))
  file.create(file.path(probe_dir, paste0("request-", name)))
  end <- Sys.time() + 240
  while (!file.exists(answer) && Sys.time() < end) Sys.sleep(0.5)
  if (!file.exists(answer)) { note(paste0("PROBE ", name), "no answer"); return(invisible(NULL)) }
  file.copy(answer, file.path(out, paste0("probe-", name, ".json")), overwrite = TRUE)
  value <- jsonlite::fromJSON(answer, simplifyVector = FALSE)
  short <- lapply(value$states, function(state) if (is.null(state$tables)) state$error %||% state$object_error %||% "no tables" else
    paste(vapply(names(state$tables), function(t) sprintf("%s %sx%s %s", t, state$tables[[t]]$rows, state$tables[[t]]$columns, state$tables[[t]]$hash), ""), collapse = " | "))
  note(paste0("PROBE ", name), list(current = value$current_state, history = paste(unlist(value$history), collapse = " > "), tables = short,
    marks = paste(names(value$tab_status), unlist(value$tab_status), collapse = " "), da = value$da, da_status = value$da_status, error = value$error))
  invisible(value)
}
table_hash <- function(value) {
  value <- value[order(names(value))]
  substr(digest::digest(lapply(value, function(column) if (is.numeric(column)) signif(as.numeric(column), 10) else as.character(column)), algo = "sha256"), 1L, 16L)
}
# the text files the user is left with, and the row counts of the result tables
files <- function(x, label) {
  target <- file.path(out, "files", label)
  dir.create(target, recursive = TRUE, showWarnings = FALSE)
  base <- x$project_root
  all <- list.files(base, recursive = TRUE, full.names = TRUE)
  rel <- substring(all, nchar(base) + 2L)
  info <- file.info(all)
  writeLines(sprintf("%s\t%s\t%s", format(info$mtime, "%H:%M:%S"), info$size, rel), file.path(target, "listing.txt"))
  wanted <- grepl("(study_parameters.*\\.txt|analysis_record.*\\.json|config\\.ini|_report\\.(html|md))$", rel) & info$size < 3e7 & !grepl("cache", rel, ignore.case = TRUE)
  for (i in which(wanted)) file.copy(all[[i]], file.path(target, paste0(gsub("[^A-Za-z0-9._-]+", "_", rel[[i]]), if (grepl("ini$", rel[[i]])) ".txt" else "")))
  for (i in which(grepl("report.*\\.(docx|html)$", rel, ignore.case = TRUE))) {
    text <- file.path(target, paste0(gsub("[^A-Za-z0-9._-]+", "_", rel[[i]]), ".txt"))
    try(system2("pandoc", c("-t", "plain", "--wrap=none", shQuote(all[[i]]), "-o", shQuote(text)), stdout = FALSE, stderr = FALSE, timeout = 120))
  }
  tables <- list()
  for (i in which(grepl("(_long_annot.*\\.(xlsx|tsv|csv)|de_results.*\\.csv|da_results.*\\.(csv|tsv|xlsx))$", rel))) {
    tables[[rel[[i]]]] <- tryCatch({
      data <- if (grepl("xlsx$", rel[[i]])) { if (requireNamespace("readxl", quietly = TRUE)) as.data.frame(readxl::read_xlsx(all[[i]])) else openxlsx::read.xlsx(all[[i]]) } else
        utils::read.delim(all[[i]], sep = if (grepl("csv$", rel[[i]])) "," else "\t")
      list(hash = table_hash(data), time = format(info$mtime[[i]], "%H:%M:%S"), rows = nrow(data), first_column = names(data)[[1L]], distinct_first = length(unique(data[[1L]])))
    }, error = function(e) conditionMessage(e))
  }
  note(paste0("FILES ", label), tables)
}

lane <- h$read_e2e_manifest()[[lane_id]]
omic <- lane$omic_type
id <- function(stage, input) h$e2e_input_id(omic, stage, input)
go <- function(x, name) { if (!length(name) || !nzchar(name)) stop("go(): no tab name"); h$e2e_switch_workflow_tab(x$driver, omic, name, timeout = 60000L); settle(x, 120, 2000) }
stages <- switch(omic, proteomics = uxProtStages(lane), transcriptomics = uxTrxStages(lane), uxFeatureStages(lane))
limpa <- isTRUE(lane$use_limpa)
tabs <- switch(omic,
  proteomics = list(qc = "quality_control", norm = "normalization", da = "differential_expression", enrich = "enrichment_analysis", summary = "session_summary"),
  list(qc = "qc", norm = "norm", da = "de", enrich = "enrichment", summary = "summary"))
uxCaptureStart(out)
.ux$active <- TRUE
sys.source(file.path("tests", "ux-verify-e", "cases.R"), envir = globalenv())
if (startsWith(case, "audit")) sys.source(file.path("tests", "ux-verify-e", "audit.R"), envir = globalenv())
if (startsWith(case, "audit-compat")) sys.source(file.path("tests", "ux-verify-e", "compat.R"), envir = globalenv())
run_case()
if (exists("compat_verdict")) compat_verdict()
note("minutes", round(as.numeric(difftime(Sys.time(), started, units = "mins")), 1))
