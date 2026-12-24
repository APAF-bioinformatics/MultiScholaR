# UX audit verification runs (test tooling only, throwaway branch). From the package root:
#   MULTISCHOLAR_UX_CAPTURE_DIR=ux-out Rscript tests/ux-verify-b/run.R <case> [argument]
# Uses the UX capture tool's screenshots (tests/ux-capture) and the browser lanes' helpers. Synthetic fixtures only.
arguments <- commandArgs(trailingOnly = TRUE)
case <- arguments[[1L]]
argument <- if (length(arguments) > 1L) arguments[[2L]] else ""
out <- file.path(Sys.getenv("MULTISCHOLAR_UX_CAPTURE_DIR", "ux-out"), case)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
out <- normalizePath(out)
Sys.setenv(MULTISCHOLAR_E2E_ARTIFACT_DIR = file.path(out, "failure-artifacts"))
package <- normalizePath(".")

# the trial repairs of the shell, applied to this checkout only (the case "menu")
patch <- function(file, from, to) {
  text <- readLines(file)
  hit <- which(text == from)
  if (length(hit) != 1L) stop("patch: ", length(hit), " lines match in ", file)
  text[hit] <- to
  writeLines(text, file)
}
fix <- Sys.getenv("UXVB_FIX")
if (fix %in% c("oneline", "container")) patch("R/app_server.R", "                return(result)", "                result")
if (fix %in% "container") patch("R/app_ui.R", "        testid(uiOutput(\"dynamic_tabs\"), \"dynamic-tabs-container\")",
  "        testid(uiOutput(\"dynamic_tabs\", class = \"tab-content\"), \"dynamic-tabs-container\")")

suppressMessages(pkgload::load_all(package, quiet = TRUE, export_all = TRUE, helpers = FALSE))
h <- new.env(parent = asNamespace("MultiScholaR"))
for (file in c("helper-e2e-manifest.R", "helper-e2e-browser.R", "helper-gui-entry.R", "helper-e2e-enrichment-doubles.R")) {
  sys.source(file.path("tests", "testthat", file), envir = h)
}
for (file in c("capture.R", "journeys.R")) sys.source(file.path("tests", "ux-capture", file), envir = globalenv())
if (!h$e2e_browser_dependencies_available()) stop("shinytest2, chromote or Chrome is missing: no browser run happened")
# one size per picture is enough here
uxSizes <- list(c(1440L, 900L), c(1440L, 900L))

h$e2e_launch_spec <- function(launch_surface = "run_app") {
  values <- list(app_root = package, python = Sys.getenv("RETICULATE_PYTHON"))
  launch <- function() {
    setwd(app_root)
    options(warn = 0)
    if (nzchar(python)) Sys.setenv(RETICULATE_PYTHON = python)
    options(multischolar.test_mode = TRUE, MultiScholaR.ruv_design_panel = FALSE)
    pkgload::load_all(export_all = FALSE, helpers = FALSE, attach_testthat = FALSE)
    run_app(test_mode = TRUE)
  }
  environment(launch) <- list2env(values, parent = globalenv())
  launch
}
base_new_driver <- h$e2e_new_app_driver
h$e2e_new_app_driver <- function(case_id, ...) {
  driver <- base_new_driver(case_id, ..., width = 1440L, height = 900L)
  .ux$console_seen <- 0L
  driver
}
started <- Sys.time()
notes <- list()
note <- function(key, value) {
  notes[[length(notes) + 1L]] <<- list(key = key, time = format(Sys.time(), "%H:%M:%S"), value = value)
  jsonlite::write_json(notes, file.path(out, "notes.json"), auto_unbox = TRUE, null = "null", pretty = TRUE)
  cat("NOTE", key, "=>", substr(as.character(jsonlite::toJSON(value, auto_unbox = TRUE, null = "null")), 1L, 1500L), "\n")
}
step <- function(name, code) {
  uxProgress("== %s", name)
  tryCatch({ force(code); TRUE }, error = function(e) {
    note(paste0("SCRIPT-STOPPED:", name), substr(conditionMessage(e), 1L, 1500L))
    FALSE
  })
}
launches <- 0L
start <- function(x) {
  for (attempt in 1:3) {
    failed <- tryCatch({
      x$driver <- h$e2e_new_app_driver(case_id = paste("uxvb", case, sep = "-"), launch_surface = "run_app", timeout = 90000L, load_timeout = 300000L)
      NULL
    }, error = function(e) e)
    if (is.null(failed)) return(invisible())
    if (attempt == 3L || !grepl("debugging port", paste(conditionMessage(failed), conditionMessage(failed$parent %||% failed)))) stop(failed)
    Sys.sleep(20)
  }
}
stop_app <- function(x) {
  launches <<- launches + 1L
  parts <- tryCatch(uxLogParts(x$driver), error = function(e) NULL)
  if (!is.null(parts)) writeLines(c("---- stderr ----", parts$stderr, "---- stdout ----", parts$stdout),
    file.path(out, sprintf("app-log-%d.txt", launches)), useBytes = TRUE)
  tryCatch(uxBounded(x$driver$stop(), 60), error = function(e) tryCatch(x$driver$stop(), error = function(e2) NULL))
}
uxBounded <- function(expr, seconds) { setTimeLimit(elapsed = seconds, transient = TRUE); on.exit(setTimeLimit()); expr }
uxRestart <- function(x) { stop_app(x); start(x) }
context <- function(label) {
  x <- new.env()
  x$label <- label
  x$project_root <- file.path(tempdir(), paste0(label, "-", sample(1e6, 1L)))
  dir.create(x$project_root, recursive = TRUE)
  x$project_root <- normalizePath(x$project_root)
  x
}
js <- function(x, script) tryCatch(x$driver$get_js(script, timeout = 30000), error = function(e) paste("JS failed:", conditionMessage(e)))
gone <- function(x) isTRUE(js(x, "!!document.getElementById('msr-disconnect-box')||!!document.getElementById('shiny-disconnected-overlay')"))
# waits until the page is quiet or the session has ended; the seconds waited
settle <- function(x, seconds = 60, quiet = 1500) {
  from <- Sys.time()
  repeat {
    if (gone(x)) break
    if (uxIdle(x$driver, duration = quiet, timeout = 5000)) break
    if (as.numeric(difftime(Sys.time(), from, units = "secs")) > seconds) break
  }
  round(as.numeric(difftime(Sys.time(), from, units = "secs")), 1)
}
click <- function(x, testid, seconds = 60) {
  h$e2e_call_driver_method(x$driver, "click", selector = sprintf("[data-testid=\"%s\"]", testid))
  Sys.sleep(0.5)
  settle(x, seconds)
}
shot <- function(x, id, did) uxShot(x$driver, id, did, force = TRUE)
text_of <- function(x, testid) js(x, sprintf("(function(){var e=document.querySelector('[data-testid=\"%s\"]');return e?(e.innerText||'').replace(/\\s+/g,' ').trim():null;})()", testid))
messages <- function(x) js(x, "JSON.stringify({alerts:Array.from(document.querySelectorAll('.alert')).filter(function(e){return e.checkVisibility();}).map(function(e){return (e.innerText||'').replace(/\\s+/g,' ').trim().slice(0,600);}),notifications:Array.from(document.querySelectorAll('.shiny-notification')).map(function(e){return e.innerText;}),modals:Array.from(document.querySelectorAll('.modal')).filter(function(e){return e.checkVisibility();}).map(function(e){return e.innerText;})})")
setup <- function(x, tiles = character(), reuse = FALSE) {
  if (length(tiles)) h$e2e_select_omics(x$driver, tiles, timeout = 30000L)
  h$e2e_complete_project_setup(x$driver, x$label, x$project_root, timeout = 30000L)
  settle(x, 60)
  if (reuse) click(x, "btn-reuse-project", 120)
  settle(x, 120, 3000)
}
sys.source(file.path("tests", "ux-verify-b", paste0("case-", sub("-.*$", "", case), ".R")), envir = globalenv())
run_case()
note("minutes", round(as.numeric(difftime(Sys.time(), started, units = "mins")), 1))
