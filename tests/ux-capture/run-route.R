# UX capture of one route (test tooling only; see tests/ux-capture/README.md). From the package root:
#   MULTISCHOLAR_UX_CAPTURE_DIR=ux-out Rscript tests/ux-capture/run-route.R <route> <journey|controls>
# journey: drives the route and captures every page and state, then scans each page (axe-core, Tab key, downloads).
# early, after: the control test, in its own app sessions: before any data (press too early, bad input), after the journey.
# after2: the after phase walking the tabs in the other order, so the two together reach more controls in their time limit.
# The exit status is 0 whenever evidence was produced; app failures are findings, written to findings.json.

arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) != 2L || !arguments[[2L]] %in% c("journey", "early", "after", "after2", "light", "real", "extra", "contrast")) stop("usage: run-route.R <route> <journey|early|after|after2|light|real|extra>")
route <- arguments[[1L]]
mode <- arguments[[2L]]
root <- Sys.getenv("MULTISCHOLAR_UX_CAPTURE_DIR")
if (!nzchar(root)) stop("MULTISCHOLAR_UX_CAPTURE_DIR is not set")
out <- file.path(root, route, mode)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
out <- normalizePath(out)
Sys.setenv(MULTISCHOLAR_E2E_ARTIFACT_DIR = file.path(out, "failure-artifacts"))

package <- normalizePath(".")
suppressMessages(pkgload::load_all(package, quiet = TRUE, export_all = TRUE, helpers = FALSE))
h <- new.env(parent = asNamespace("MultiScholaR"))
for (file in c("helper-e2e-manifest.R", "helper-e2e-browser.R", "helper-gui-entry.R", "helper-e2e-enrichment-doubles.R")) {
  sys.source(file.path("tests", "testthat", file), envir = h)
}
for (file in c("capture.R", "journeys.R", "pages.R", "controls.R")) sys.source(file.path("tests", "ux-capture", file), envir = globalenv())
if (!h$e2e_browser_dependencies_available()) stop("shinytest2, chromote or Chrome is missing: no browser run happened")

definition <- uxRoute(route)
# "real" (chooser) and "extra" (shell) are second journeys of their route, written to their own folder.
if (mode %in% c("real", "extra")) {
  if (is.null(definition[[mode]])) stop("route ", route, " has no ", mode, " journey")
  definition$stages <- definition[[mode]]
}
for (name in names(definition$env)) do.call(Sys.setenv, definition$env[name])
if (identical(route, "integration")) {
  # MOFA2 needs a Python with mofapy2 (the bundle's pins); without it the Model tab's refusal is what gets captured.
  venv <- file.path(tempdir(), "mofa-venv")
  status <- system(sprintf("python3 -m venv %s && %s/bin/pip install -q mofapy2==0.7.3 numpy==1.26.4 scipy==1.12.0 pandas==2.2.1 h5py==3.10.0 scikit-learn==1.4.0", venv, venv))
  if (status == 0L) Sys.setenv(RETICULATE_PYTHON = file.path(venv, "bin", "python"))
  cat("mofapy2 environment status:", status, "\n")
}

# ---- the app as the lanes launch it, with the route's variations -----------------------------------------------------
h$e2e_launch_spec <- function(launch_surface = "run_app") {
  values <- list(app_root = package, test_mode = !nzchar(Sys.getenv("UX_TEST_MODE_OFF")),
    shipped_ruv = nzchar(Sys.getenv("UX_SHIPPED_RUV")), coregulation = nzchar(Sys.getenv("UX_COREGULATION")),
    gost_double = nzchar(Sys.getenv("UX_GOST_DOUBLE")), python = Sys.getenv("RETICULATE_PYTHON"))
  launch <- function() {
    setwd(app_root)
    # shinytest2 sets warn = 2 in the app's process when the runner is started from the package root (the lanes start
    # from tests/testthat and do not get it): warnings must not become errors, so the app behaves as shipped
    options(warn = 0)
    if (nzchar(python)) Sys.setenv(RETICULATE_PYTHON = python)
    options(multischolar.test_mode = test_mode)
    if (!shipped_ruv) options(MultiScholaR.ruv_design_panel = FALSE)
    if (coregulation) options(MultiScholaR.coregulation_view = TRUE)
    pkgload::load_all(export_all = FALSE, helpers = FALSE, attach_testthat = FALSE)
    if (gost_double) {
      doubles <- new.env()
      sys.source(file.path("tests", "testthat", "helper-e2e-enrichment-doubles.R"), envir = doubles)
      utils::assignInNamespace("gost", doubles$fake_gost, "gprofiler2")
    }
    run_app(test_mode = test_mode)
  }
  environment(launch) <- list2env(values, parent = globalenv())
  launch
}

# ---- hooks: a capture after every action the lanes' helpers make ------------------------------------------------------
.uxc$journey_ops <- list()
ux_capturing <- mode %in% c("journey", "real", "extra")
base_new_driver <- h$e2e_new_app_driver
h$e2e_new_app_driver <- function(case_id, ...) {
  driver <- base_new_driver(case_id, ..., width = 1440L, height = 900L)
  .ux$console_seen <- 0L
  driver
}
note_op <- function(driver, selector_js) {
  id <- tryCatch(driver$get_js(sprintf("(function(){var e=%s;if(!e){return null;}var t=e.matches('button,a,input,select,textarea,.omic-selection-box')?e:(e.querySelector('button,a,input,select,textarea')||e);return t.id||null;})()", selector_js)), error = function(e) NULL)
  if (!is.null(id) && nzchar(id)) .uxc$journey_ops[[length(.uxc$journey_ops) + 1L]] <- id
}
hook <- function(name, before = FALSE, operates = NULL) {
  base <- h[[name]]
  force(base)
  h[[name]] <- function(driver, ...) {
    args <- list(...)
    first <- if (length(args)) paste(utils::head(as.character(unlist(args[[1L]])), 3L), collapse = ",") else ""
    words <- vapply(Filter(is.character, args), function(a) paste(utils::head(basename(a), 3L), collapse = ","), "")
    did <- paste(c(sub("^e2e_", "", name), words), collapse = " ")
    if (before && ux_capturing) uxShot(driver, first, paste("before:", did), "before")
    if (identical(operates, "testid")) note_op(driver, sprintf("document.querySelector('[data-testid=\"%s\"]')", first))
    if (identical(operates, "id")) .uxc$journey_ops[[length(.uxc$journey_ops) + 1L]] <- first
    value <- base(driver, ...)
    if (ux_capturing) uxShot(driver, first, did, "after")
    invisible(value)
  }
}
for (name in c("e2e_click_testid")) hook(name, before = TRUE, operates = "testid")
for (name in c("e2e_click_input_id", "e2e_trigger_action_input_id")) hook(name, before = TRUE, operates = "id")
for (name in c("e2e_set_input", "e2e_set_input_and_idle", "e2e_set_selectize_values", "e2e_upload_file")) hook(name, operates = "id")
for (name in c("e2e_switch_workflow_tab", "e2e_wait_for_step_status", "e2e_wait_for_r6_state", "e2e_wait_for_selector", "e2e_wait_for_output_text")) hook(name)

# ---- the route's session ----------------------------------------------------------------------------------------------
findings <- list()
finding <- function(where, stage, message) {
  findings[[length(findings) + 1L]] <<- list(phase = where, stage = stage, message = substr(message, 1L, 4000L),
    last_control = .ux$last_control, time = format(Sys.time(), "%H:%M:%S"))
  jsonlite::write_json(findings, file.path(out, "findings.json"), auto_unbox = TRUE, null = "null", pretty = TRUE)
  cat("FINDING", where, stage, message, "\n")
}
save_logs <- function(x, name) {
  parts <- tryCatch(uxLogParts(x$driver), error = function(e) NULL)
  if (is.null(parts)) return(invisible())
  browser <- vapply(parts$entries, function(e) paste(e$location[[1L]], e$level[[1L]], e$message[[1L]]), "")
  writeLines(c("---- browser and driver ----", browser, "---- app stderr ----", parts$stderr, "---- app stdout ----", parts$stdout),
    file.path(out, paste0(name, "-app-logs.txt")), useBytes = TRUE)
}

applet_process <- NULL
new_context <- function(name) {
  x <- new.env()
  x$label <- paste0("ux_", route)
  x$project_root <- file.path(tempdir(), paste0(route, "-", mode, "-", name, "-", sample(1e6, 1L)))
  dir.create(x$project_root, recursive = TRUE)
  x$project_root <- normalizePath(x$project_root)
  x$dir <- out
  x$notes <- list()
  x$name <- name
  x
}
# Chrome sometimes misses its 10 second start-up window on a runner: the launch alone is tried three times.
start <- function(x) {
  for (attempt in 1:2) {
    failed <- tryCatch({ start_once(x); NULL }, error = function(e) e)
    if (is.null(failed)) return(invisible())
    if (!grepl("debugging port", paste(conditionMessage(failed), conditionMessage(failed$parent %||% failed)))) stop(failed)
    message("Chrome did not start, trying again")
    Sys.sleep(20)
  }
  start_once(x)
}
start_once <- function(x) {
  if (isTRUE(definition$applet)) {
    applet_process <<- uxStartApplet(x)
    x$driver <- shinytest2::AppDriver$new("http://127.0.0.1:7461", name = "applet", width = 1440L, height = 900L, load_timeout = 180000L, timeout = 60000L)
    .ux$console_seen <- 0L
  } else {
    x$driver <- h$e2e_new_app_driver(case_id = paste(route, mode, x$name, sep = "-"), launch_surface = "run_app",
      timeout = 90000L, load_timeout = 300000L)
  }
}
stop_context <- function(x) {
  save_logs(x, x$name)
  tryCatch(uxBounded(x$driver$stop(), 60), error = function(e) NULL)
  if (!is.null(applet_process)) { applet_process$kill(); applet_process <<- NULL }
}
uxRestart <- function(x) {
  save_logs(x, paste0(x$name, "-first"))
  tryCatch(x$driver$stop(), error = function(e) NULL)
  start(x)
}
# The standalone design applet in its own R process (RunApplet blocks and opens a browser).
uxStartApplet <- function(x) {
  lane <- h$read_e2e_manifest()[["prot_dia"]]
  report <- normalizePath(h$e2e_lane_seed_path(lane))
  process <- callr::r_bg(function(package, report, root) {
    suppressMessages(pkgload::load_all(package, quiet = TRUE, export_all = TRUE, helpers = FALSE))
    options(shiny.port = 7461, shiny.host = "127.0.0.1", browser = function(url) invisible(NULL))
    dirs <- list(source_dir = file.path(root, "scripts"), output_dir = file.path(root, "results"))
    for (dir in dirs) dir.create(dir, recursive = TRUE)
    project_dirs <- list(proteomics_ux = dirs)
    data_tbl <- utils::read.delim(report, check.names = FALSE)
    config_list <- list()
    RunApplet("designMatrix", "proteomics", "ux")
  }, args = list(package = package, report = report, root = x$project_root),
    stdout = file.path(out, "applet-process.log"), stderr = "2>&1")
  for (i in 1:180) {
    Sys.sleep(1)
    if (!process$is_alive()) stop("the applet process ended: see applet-process.log")
    if (!inherits(try(suppressWarnings(readLines("http://127.0.0.1:7461", n = 1L)), silent = TRUE), "try-error")) return(process)
  }
  stop("the applet did not listen within 180 s")
}

run_stages <- function(x, stages, phase) {
  for (name in names(stages)) {
    uxProgress("== %s stage %s", phase, name)
    ok <- tryCatch({ stages[[name]](x); TRUE }, error = function(e) {
      finding(phase, name, conditionMessage(e))
      uxShot(x$driver, paste0("failed_", name), paste("the journey stopped here:", conditionMessage(e)), "failure", force = TRUE)
      FALSE
    })
    if (!ok) return(FALSE)
  }
  TRUE
}

started <- Sys.time()
uxCaptureStart(out)
completed <- FALSE
write_summary <- function() {
  pngs <- length(list.files(out, pattern = "[.]png$", recursive = TRUE))
  summary <- list(route = route, mode = mode, completed = completed,
    minutes = round(as.numeric(difftime(Sys.time(), started, units = "mins")), 1),
    pages_captured = length(.ux$seen_pages), tabs_in_inventory = length(.ux$tabs_found),
    tabs_captured = sum(names(.ux$tabs_found) %in% .ux$seen_tabs), captures = .ux$seq, png = pngs, findings = length(findings))
  if (file.exists(file.path(out, "controls.json"))) {
    controls <- jsonlite::fromJSON(file.path(out, "controls.json"), simplifyVector = FALSE)
    summary$controls_total <- controls$total
    summary$controls_operated <- controls$operated
  }
  jsonlite::write_json(summary, file.path(out, "summary.json"), auto_unbox = TRUE, pretty = TRUE)
  summary
}
if (identical(mode, "contrast")) {
  # audit-shell-1224: contrast of every visible text, sampled during the journey (dark) and on every page after it in both themes
  js <- paste(readLines("tests/ux-audit/contrast.js"), collapse = "\n")
  x <- new_context("contrast")
  start(x)
  .ux$active <- FALSE
  x$driver$get_js(js)
  completed <- run_stages(x, definition$stages, "contrast")
  source("tests/ux-audit/sig.R")
  utils::write.table(audSig(x$project_root), file.path(out, "files.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  x$driver$get_js(js)
  dynamic <- x$driver$get_js("JSON.stringify(Object.keys(window.__audSeen).map(function(k){return window.__audSeen[k];}))")
  writeLines(dynamic, file.path(out, "during.json"))
  x$driver$get_js("(function(){window.__audOff=true;var s=document.createElement('style');s.id='ux-still';s.textContent='*,*:before,*:after{transition:none !important;animation:none !important}';document.head.appendChild(s);return true;})()")
  .ux$active <- TRUE
  rows <- list()
  look <- function(driver, state) {
    key <- uxPageKey(state)
    if (!is.null(rows[[key]])) return(invisible())
    uxIdle(driver, duration = 800, timeout = 15000)
    one <- function(dark) {
      driver$get_js(sprintf("(function(){document.body.classList.toggle('dark-mode',%s);void document.body.offsetHeight;return true;})()", tolower(dark)))
      Sys.sleep(0.4)
      jsonlite::fromJSON(driver$get_js("JSON.stringify(window.__audC())"), simplifyVector = FALSE)
    }
    light <- one(FALSE)
    st <- uxState(driver)
    tryCatch(uxPng(driver, file.path(out, sprintf("%03d-light.png", length(rows) + 1L)), 1440L, st$page_height), error = function(e) NULL)
    dark <- one(TRUE)
    tryCatch(uxPng(driver, file.path(out, sprintf("%03d-dark.png", length(rows) + 1L)), 1440L, st$page_height), error = function(e) NULL)
    rows[[key]] <<- list(n = length(rows) + 1L, page = uxPageTitle(state), dark = dark, light = light)
    jsonlite::write_json(unname(rows), file.path(out, "contrast.json"), auto_unbox = TRUE, pretty = TRUE)
    uxProgress("contrast %s dark %d light %d", uxPageTitle(state), length(dark), length(light))
  }
  first <- uxState(x$driver)
  if (!is.null(first)) look(x$driver, first)
  tryCatch(uxWalk(x$driver, look), error = function(e) finding("contrast walk", "", conditionMessage(e)))
  stop_context(x)
} else if (identical(mode, "light")) {
  # light-theme images only, one per page: the journey reaches the states, then every page is visited once
  x <- new_context("light")
  start(x)
  .ux$active <- FALSE
  completed <- run_stages(x, definition$stages, "light")
  .ux$active <- TRUE
  seen <- list()
  shoot <- function(driver, state) {
    key <- uxPageKey(state)
    if (!is.null(seen[[key]])) return(invisible())
    uxIdle(driver, duration = 500, timeout = 8000)
    state <- uxState(driver)
    if (is.null(state)) return(invisible())
    file <- sprintf("%03d_%s@1440-light.png", length(seen) + 1L, substr(gsub("[^A-Za-z0-9]+", "-", uxPageTitle(state)), 1L, 90L))
    failed <- tryCatch({ uxViewport(driver, uxSizes[[1L]]); uxLightPng(driver, file.path(out, file), state$page_height, state$dark_mode); NULL },
      error = function(e) conditionMessage(e))
    seen[[key]] <<- list(page = uxPageTitle(state), file = if (is.null(failed)) file else NA, error = failed)
    jsonlite::write_json(unname(seen), file.path(out, "light.json"), auto_unbox = TRUE, null = "null", pretty = TRUE)
    uxProgress("light %s", uxPageTitle(state))
  }
  first <- uxState(x$driver)
  if (!is.null(first)) shoot(x$driver, first)
  tryCatch(uxWalk(x$driver, shoot), error = function(e) finding("light walk", "", conditionMessage(e)))
  stop_context(x)
} else if (ux_capturing) {
  # intermediate captures stop after this many minutes; stage results and the page pass are still taken
  .ux$deadline <- as.numeric(Sys.time()) + 60 * as.numeric(Sys.getenv("UX_JOURNEY_MINUTES", "25"))
  x <- new_context("journey")
  start(x)
  completed <- run_stages(x, definition$stages, mode)
  write_summary()
  if (identical(mode, "journey")) tryCatch(uxPagePass(x$driver, out, deadline = Sys.time() + 14 * 60), error = function(e) finding("page pass", "", conditionMessage(e)))
  uxProjectFiles(x$project_root, file.path(out, "project-files.json"))
  jsonlite::write_json(x$notes, file.path(out, "notes.json"), auto_unbox = TRUE, null = "null", pretty = TRUE)
  stop_context(x)
} else {
  # One control-test phase per run: "early" (before any data: press too early, bad files on the import page) or "after"
  # (the finished journey).
  seconds <- 60 * as.numeric(Sys.getenv("UX_CONTROL_MINUTES", "52"))
  .uxc$sweep_home <- identical(route, "shell")
  make <- function(name) { x <- new_context(name); start(x); x }
  stages <- definition$stages
  if (identical(mode, "early")) stages <- stages[1L]
  if (startsWith(mode, "after") && !is.null(definition$sweep_after)) stages <- stages[seq_len(match(definition$sweep_after, names(stages)))]
  completed <- uxControlPhase(mode, make, function(x) run_stages(x, stages, mode), stop_context, seconds,
    only = if (startsWith(mode, "after")) definition$sweep_only, finding = finding,
    reverse = !identical(mode, "after2"))  # after2 walks the tabs forward, so it reaches what "after" runs out of time for
  uxWriteControls(out)
}
uxWriteInventory()

# The tabs the UI code declares, to set beside the tabs found in the running app.
static_tabs <- function(ui) {
  html <- paste(as.character(htmltools::renderTags(ui)$html), collapse = "\n")
  tokens <- regmatches(html, gregexpr("<a[^>]*data-toggle=\"tab\"[^>]*>", html))[[1L]]
  as.list(unique(sub(".*data-value=\"([^\"]*)\".*", "\\1", grep("data-value=", tokens, value = TRUE))))
}
declared <- list()
for (name in grep("^mod_.*_ui$", ls(asNamespace("MultiScholaR")), value = TRUE)) {
  tabs <- tryCatch(static_tabs(get(name, asNamespace("MultiScholaR"))("static")), error = function(e) list())
  if (length(tabs)) declared[[name]] <- tabs
}
jsonlite::write_json(declared, file.path(out, "static_tabs.json"), auto_unbox = TRUE, pretty = TRUE)

summary <- write_summary()
cat("UX-SUMMARY", as.character(jsonlite::toJSON(summary, auto_unbox = TRUE)), "\n")
if (ux_capturing && summary$png == 0L) quit(save = "no", status = 1L)
