# Windows: the installed Electron application (the tester's build, bb158bdad) started with remote debugging, driven
# over CDP through the tester's path (proteomics; project set up, mixed species ticked, back Home, tile off and on,
# second project setup; import of the PXD055981 stand-in with "Mixed species FASTA"; organism confirmed; design A/B,
# contrast A-B; Save Design; the real UniProt lookup). Records CDP websocket events, the page's socket close code and
# reason, modal shown/hidden, the disconnect overlay, page lifecycle and target events, a probe every 5 s (with the
# page's visibility) and screenshots every 60 s.
# HANG_VARIANT: plain | minimise (window minimised 30 s into the save until the lookup ends) | hide (window hidden
# likewise) | reload (the renderer reloaded 60 s into the lookup).
# usage: Rscript --vanilla win-drive.R <MultiScholaR.exe> <data dir> <out dir> <harness checkout>
args <- commandArgs(trailingOnly = TRUE)
app_exe <- args[[1L]]; data_dir <- args[[2L]]; out <- args[[3L]]; harness <- args[[4L]]
variant <- Sys.getenv("HANG_VARIANT", "plain")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages(library(testthat))
source(file.path(harness, "tests/testthat/helper-e2e-browser.R"))

events <- file(file.path(out, "browser-events.jsonl"), open = "w")
now_ms <- function() round(as.numeric(Sys.time()) * 1000)
emit <- function(kind, ...) {
    line <- tryCatch(jsonlite::toJSON(list(t = now_ms(), kind = kind, ...), auto_unbox = TRUE, null = "null", force = TRUE),
        error = function(e) jsonlite::toJSON(list(t = now_ms(), kind = kind, emit_error = conditionMessage(e)), auto_unbox = TRUE))
    writeLines(line, events); flush(events)
}
step <- function(msg) { emit("step", msg = msg); cat(format(Sys.time(), "%H:%M:%OS3"), "STEP", msg, "\n"); flush(stdout()) }
safe <- function(f) function(x) tryCatch(f(x), error = function(e) emit("callback-error", msg = conditionMessage(e)))
argtext <- function(a) { v <- a$value; if (is.null(v)) v <- a$description; if (is.null(v)) "" else paste(as.character(unlist(v)), collapse = " ") }
flags <- new.env(); flags$uniprot_hidden <- NULL; flags$overlay <- NULL; flags$load <- 0L

# ------------------------------------------------------------------ start the installed application
Sys.setenv(MULTISCHOLAR_TEST_MODE = "1", MSR_LIFECYCLE_LOG = file.path(out, "shell-lifecycle.jsonl"))
step(paste("start", app_exe, "variant", variant))
system2(app_exe, c("--remote-debugging-port=9222", "--remote-allow-origins=*", "--enable-logging=file",
    paste0("--log-file=", file.path(out, "electron-chromium.log"))), wait = FALSE)
page_target <- NULL
deadline <- Sys.time() + 600
while (is.null(page_target) && Sys.time() < deadline) {
    Sys.sleep(2)
    list <- tryCatch(jsonlite::fromJSON("http://127.0.0.1:9222/json/list", simplifyVector = FALSE), error = function(e) NULL)
    for (t in list) if (identical(t$type, "page") && grepl("^http://127\\.0\\.0\\.1:[0-9]+/", t$url)) page_target <- t
}
if (is.null(page_target)) { step("no application page on the debugging port"); quit(status = 1L) }
app_url <- sub("^(http://127\\.0\\.0\\.1:[0-9]+/).*$", "\\1", page_target$url)
step(paste("application page", app_url, "target", page_target$id))
m <- chromote::Chromote$new(browser = chromote::ChromeRemote$new(host = "127.0.0.1", port = 9222))
b <- chromote::ChromoteSession$new(parent = m, targetId = page_target$id, wait_ = TRUE)

b$Network$enable()
b$Network$webSocketCreated(callback_ = safe(function(x) emit("ws-created", id = x$requestId, url = x$url)))
b$Network$webSocketHandshakeResponseReceived(callback_ = safe(function(x) emit("ws-handshake", id = x$requestId, status = x$response$status)))
b$Network$webSocketClosed(callback_ = safe(function(x) emit("ws-closed", id = x$requestId, cdp_ts = x$timestamp)))
b$Network$webSocketFrameError(callback_ = safe(function(x) emit("ws-frame-error", id = x$requestId, msg = x$errorMessage)))
b$Network$webSocketFrameReceived(callback_ = safe(function(x) { p <- x$response$payloadData
    emit("ws-recv", id = x$requestId, bytes = nchar(p, type = "bytes"), head = substr(p, 1, 200)) }))
b$Network$webSocketFrameSent(callback_ = safe(function(x) { p <- x$response$payloadData
    emit("ws-sent", id = x$requestId, bytes = nchar(p, type = "bytes"), head = substr(p, 1, 200)) }))
b$Network$loadingFailed(callback_ = safe(function(x) emit("net-failed", id = x$requestId, err = x$errorText, canceled = isTRUE(x$canceled))))
b$Runtime$enable()
b$Runtime$consoleAPICalled(callback_ = safe(function(x) {
    text <- substr(paste(vapply(x$args, argtext, ""), collapse = " "), 1, 2000)
    if (grepl("modal-hidden", text) && grepl("Retrieving UniProt", text) && is.null(flags$uniprot_hidden)) flags$uniprot_hidden <- Sys.time()
    if (grepl("overlay-appeared", text) && is.null(flags$overlay)) flags$overlay <- Sys.time()
    if (!grepl("^HR .*shiny:message", text)) emit("console", type = x$type, text = text)
}))
b$Runtime$exceptionThrown(callback_ = safe(function(x) emit("exception", text = x$exceptionDetails$text,
    desc = substr(x$exceptionDetails$exception$description %||% "", 1, 2000))))
b$Log$enable()
b$Log$entryAdded(callback_ = safe(function(x) emit("log", level = x$entry$level, src = x$entry$source, text = substr(x$entry$text %||% "", 1, 2000))))
b$Page$enable()
b$Page$frameNavigated(callback_ = safe(function(x) if (is.null(x$frame$parentId)) emit("frame-navigated", url = x$frame$url)))
b$Page$loadEventFired(callback_ = safe(function(x) { flags$load <- flags$load + 1L; emit("load-event", n = flags$load) }))
b$Inspector$enable()
b$Inspector$targetCrashed(callback_ = safe(function(x) emit("target-crashed")))
b$Inspector$detached(callback_ = safe(function(x) emit("inspector-detached", reason = x$reason)))
m$Target$setDiscoverTargets(discover = TRUE)
m$Target$targetDestroyed(callback_ = safe(function(x) emit("target-destroyed", id = x$targetId)))
m$Target$targetCrashed(callback_ = safe(function(x) emit("target-crashed-browser", id = x$targetId, status = x$status, code = x$errorCode)))

PAGE_JS <- "
(function(){
  if (!window.Shiny || !Shiny.shinyapp || !Shiny.shinyapp.$socket) return 'no-socket';
  if (window.__hr) return 'already';
  window.__hr = [];
  function rec(kind, data){ var e = {t: Date.now(), kind: kind, data: data || {}}; window.__hr.push(e);
    try { console.log('HR ' + JSON.stringify(e)); } catch (err) {} }
  var s = Shiny.shinyapp.$socket;
  rec('instrumented', {readyState: s.readyState, url: s.url});
  s.addEventListener('close', function(e){ rec('ws-close-event', {code: e.code, reason: e.reason, wasClean: e.wasClean, visibility: document.visibilityState}); });
  s.addEventListener('error', function(e){ rec('ws-error-event', {}); });
  $(document).on('shiny:disconnected', function(){ rec('shiny:disconnected', {}); });
  $(document).on('shiny:message', function(ev){ var m = ev.message || {}; var info = {keys: Object.keys(m)};
    if (m.modal) info.modal = m.modal.type; if (m.custom) info.custom = Object.keys(m.custom); rec('shiny:message', info); });
  $(document).on('shown.bs.modal', function(ev){ rec('modal-shown', {title: $(ev.target).find('.modal-title').text().trim()}); });
  $(document).on('hidden.bs.modal', function(ev){ rec('modal-hidden', {title: $(ev.target).find('.modal-title').text().trim()}); });
  new MutationObserver(function(){ var o = document.getElementById('shiny-disconnected-overlay');
    if (o && !window.__hrOverlay) { window.__hrOverlay = Date.now(); rec('overlay-appeared', {visibility: document.visibilityState}); } })
    .observe(document.body, {childList: true});
  document.addEventListener('visibilitychange', function(){ rec('visibility', {state: document.visibilityState}); });
  window.addEventListener('pagehide', function(e){ rec('pagehide', {persisted: e.persisted}); });
  window.addEventListener('freeze', function(){ rec('freeze', {}); });
  window.addEventListener('resume', function(){ rec('resume', {}); });
  window.addEventListener('error', function(e){ rec('window-error', {message: e.message, src: e.filename, line: e.lineno}); });
  window.addEventListener('unhandledrejection', function(e){ rec('unhandled-rejection', {reason: String(e.reason)}); });
  return 'ok';
})()"
PROBE_JS <- "
(function(){
  var s = window.Shiny && Shiny.shinyapp && Shiny.shinyapp.$socket;
  return {
    connected: !!(window.Shiny && Shiny.shinyapp && Shiny.shinyapp.isConnected()),
    readyState: s ? s.readyState : null,
    overlay: !!document.getElementById('shiny-disconnected-overlay'),
    modals: Array.from(document.querySelectorAll('.modal.in, .modal.show')).map(function(m){ var t = m.querySelector('.modal-title'); return t ? t.textContent.trim() : '(untitled)'; }),
    busy: document.documentElement.classList.contains('shiny-busy'),
    visibility: document.visibilityState,
    progress: (document.getElementById('uniprot_progress_text') || {}).textContent || null,
    notifications: Array.from(document.querySelectorAll('.shiny-notification')).map(function(n){ return n.textContent.trim().slice(0, 160); }),
    instrumented: !!window.__hr
  };
})()"

js <- function(expr, timeout = 30) {
    r <- b$Runtime$evaluate(expr, returnByValue = TRUE, awaitPromise = TRUE, timeout_ = timeout)
    if (!is.null(r$exceptionDetails)) stop("JS: ", r$exceptionDetails$text, " ", r$exceptionDetails$exception$description %||% "")
    r$result$value
}
wait_js <- function(script, timeout = 30000, interval = 0.25) {
    deadline <- Sys.time() + timeout / 1000
    repeat {
        if (isTRUE(tryCatch(js(script), error = function(e) FALSE))) return(invisible(TRUE))
        if (Sys.time() > deadline) stop("wait_for_js timed out: ", substr(script, 1, 160))
        later::run_now(interval)
    }
}
wait_idle <- function(duration = 200, timeout = 30000) {
    deadline <- Sys.time() + timeout / 1000; since <- NULL
    repeat {
        busy <- tryCatch(isTRUE(js("document.documentElement.classList.contains('shiny-busy')")), error = function(e) TRUE)
        if (!busy) { since <- since %||% Sys.time(); if (as.numeric(difftime(Sys.time(), since, units = "secs")) * 1000 >= duration) return(invisible(TRUE)) } else since <- NULL
        if (Sys.time() > deadline) stop("wait_for_idle timed out")
        later::run_now(0.1)
    }
}
SET_JS <- "(function(id, value, priority){
  var el = document.getElementById(id);
  if (el && el.classList && el.classList.contains('shiny-tab-input')) { var a = el.querySelector('a[data-value=\"' + value + '\"]'); if (a) { a.click(); return 'tab'; } }
  if (el && el.type === 'checkbox') { el.checked = !!value; $(el).trigger('change'); return 'checkbox'; }
  if (el && el.selectize) { el.selectize.setValue(value, false); return 'selectize'; }
  if (el && el.tagName === 'SELECT') { $(el).val(value).trigger('change'); return 'select'; }
  if (el && (el.tagName === 'INPUT' || el.tagName === 'TEXTAREA')) { $(el).val(value); $(el).trigger('input'); $(el).trigger('change'); return 'input'; }
  var radios = document.querySelectorAll('input[type=radio][name=\"' + id + '\"]');
  if (radios.length) { radios.forEach(function(r){ if (r.value == String(value)) { r.checked = true; $(r).trigger('change'); } }); return 'radio'; }
  Shiny.setInputValue(id, value, priority === 'event' ? {priority: 'event'} : {}); return 'setInputValue';
})(%s, %s, %s)"
driver <- list(
    get_js = function(script, ...) js(script),
    run_js = function(script, ...) js(script),
    wait_for_js = function(script, timeout = 30000, ...) wait_js(script, timeout),
    wait_for_idle = function(duration = 200, timeout = 30000, ...) wait_idle(duration, timeout),
    click = function(selector, ...) js(sprintf("(function(){var e=document.querySelector(%s); if(!e) throw new Error('no element '+%s); e.click(); return true;})()",
        jsonlite::toJSON(selector, auto_unbox = TRUE), jsonlite::toJSON(selector, auto_unbox = TRUE))),
    set_inputs = function(..., wait_ = TRUE, timeout_ = 30000, allow_no_input_binding_ = FALSE, priority_ = "input") {
        values <- list(...)
        for (id in names(values)) js(sprintf(SET_JS, jsonlite::toJSON(id, auto_unbox = TRUE), jsonlite::toJSON(values[[id]], auto_unbox = TRUE),
            jsonlite::toJSON(priority_, auto_unbox = TRUE)))
        if (isTRUE(wait_)) tryCatch(wait_idle(200, timeout_), error = function(e) NULL)
        invisible(TRUE)
    },
    upload_file = function(..., wait_ = TRUE, timeout_ = 600000) {
        values <- list(...)
        for (id in names(values)) {
            root <- b$DOM$getDocument(depth = 0)$root$nodeId
            node <- b$DOM$querySelector(nodeId = root, selector = sprintf("[id=\"%s\"]", id))$nodeId
            b$DOM$setFileInputFiles(files = list(normalizePath(values[[id]], winslash = "\\")), nodeId = node)
            wait_js(sprintf("(function(){var p=document.getElementById(%s);return !!p && /complete/i.test(p.textContent);})()",
                jsonlite::toJSON(paste0(id, "_progress"), auto_unbox = TRUE)), timeout_)
        }
        invisible(TRUE)
    },
    get_value = function(output, ...) js(sprintf("(function(){var e=document.getElementById(%s);return e?e.textContent:null;})()",
        jsonlite::toJSON(output, auto_unbox = TRUE)))
)
shot <- function(name) tryCatch({
    data <- b$Page$captureScreenshot(format = "png", timeout_ = 20)$data
    writeBin(jsonlite::base64_dec(data), file.path(out, sprintf("%s.png", name))); emit("screenshot", name = name)
}, error = function(e) emit("screenshot-failed", name = name, msg = conditionMessage(e)))
window <- function(command) {
    # 6 minimise, 0 hide, 9 restore, 5 show; the main window's handle is kept from the first call.
    res <- suppressWarnings(system2("powershell", c("-NoProfile", "-ExecutionPolicy", "Bypass", "-File",
        shQuote(file.path(harness, ".github/hang-repro/win-window.ps1")), "-Show", command, "-Handle", flags$hwnd %||% "0"),
        stdout = TRUE, stderr = TRUE))
    handle <- strsplit(res[length(res)], " ")[[1]][1]
    if (is.null(flags$hwnd) && grepl("^[1-9][0-9]*$", handle)) flags$hwnd <- handle
    # A minimise or hide that found no window leaves the variant untested: the job fails (exit 3).
    if (command %in% c("6", "0") && !grepl("^[1-9][0-9]*$", handle)) flags$window_failed <- TRUE
    step(paste("window", command, ":", paste(res, collapse = " | ")))
}

# ------------------------------------------------------------------ reload once so the socket is observed from its creation
b$Page$reload()
wait_js("!!(window.Shiny && Shiny.shinyapp && Shiny.shinyapp.isConnected())", 300000)
emit("page-instrumented", result = js(PAGE_JS))
window("9")  # the handle, and the window shown normally

result <- tryCatch({
    imp <- function(x) e2e_input_id("proteomics", "import", x)
    step("home: proteomics tile and project setup")
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 120000L)
    e2e_select_omics(driver, "proteomics", timeout = 60000L)
    project1 <- file.path(Sys.getenv("RUNNER_TEMP", dirname(out)), "projects", "project1"); dir.create(project1, recursive = TRUE, showWarnings = FALSE)
    e2e_complete_project_setup(driver, "hangrepro", project1, timeout = 60000L)
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 120000L)
    step("revisit: tick mixed species, Home, tile off and on, second project setup")
    e2e_set_input(driver, imp("mixed_species_fasta"), TRUE, timeout = 60000L)
    js("$('a[data-value=\"home\"]').first().click(); true")
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    e2e_click_testid(driver, "tile-proteomics", timeout = 60000L)
    e2e_click_testid(driver, "tile-proteomics", timeout = 60000L)
    project2 <- file.path(Sys.getenv("RUNNER_TEMP", dirname(out)), "projects", "project2"); dir.create(project2, recursive = TRUE, showWarnings = FALSE)
    e2e_complete_project_setup(driver, "hangrepro", project2, timeout = 60000L)
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 120000L)
    shot("00-after-revisit")

    step("import: upload report and FASTA, DIA-NN, mixed species FASTA")
    e2e_upload_file(driver, imp("search_results_standard"), file.path(data_dir, "HR6-report.parquet"), timeout = 900000L)
    e2e_upload_file(driver, imp("fasta_file_standard"), file.path(data_dir, "human_yeast_ecoli.fasta"), timeout = 900000L)
    e2e_set_input(driver, imp("format_override"), "diann", timeout = 60000L)
    e2e_set_input(driver, imp("mixed_species_fasta"), TRUE, timeout = 60000L)
    shot("01-before-import")
    step("import: process")
    driver$click(selector = e2e_selector("prot-import-process"))
    wait_js(sprintf("document.getElementById(%s) !== null", jsonlite::toJSON(imp("confirm_organism"), auto_unbox = TRUE)), 1800000)
    shot("02-organism-modal")
    chosen <- js(sprintf("(function(){var c=document.querySelector('[name=%s]:checked');return c?c.value:null;})()",
        jsonlite::toJSON(imp("selected_organism"), auto_unbox = TRUE)))
    step(paste("import: organism confirmed with its default:", chosen %||% "<none>"))
    driver$click(selector = e2e_input_selector(imp("confirm_organism")))
    e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 1800000L)

    step("design: factors A, B; runs assigned; contrast A-B")
    builder <- function(input) e2e_input_id("proteomics", "design", paste0("builder-", input))
    e2e_switch_workflow_tab(driver, "proteomics", "design_matrix")
    e2e_wait_for_selector(driver, "prot-tab-design", timeout = 120000L)
    e2e_set_input_and_idle(driver, builder("main_tabs"), "Factors", timeout = 60000L)
    for (group in c("A", "B")) {
        e2e_set_input_and_idle(driver, builder("new_factor"), group, timeout = 60000L)
        e2e_click_input_id(driver, builder("add_factor"), timeout = 60000L)
    }
    e2e_set_input_and_idle(driver, builder("main_tabs"), "Assign Metadata", timeout = 60000L)
    available <- e2e_selectize_option_values(driver, builder("selected_runs"), timeout = 60000L)
    emit("runs-available", runs = available)
    for (group in c("A", "B")) {
        e2e_set_selectize_values(driver, builder("selected_runs"), e2e_match_available_values(paste0(group, "_", 1:3), available), timeout = 60000L)
        e2e_wait_for_input_id(driver, builder("replicate_start"), timeout = 60000L)
        e2e_set_selectize_values(driver, builder("factor1_select"), group, timeout = 60000L, multiple = FALSE)
        e2e_click_input_id(driver, builder("assign_metadata"), timeout = 60000L)
    }
    e2e_set_input_and_idle(driver, builder("main_tabs"), "Contrasts", timeout = 60000L)
    choices <- e2e_selectize_option_values(driver, builder("contrast_group1"), timeout = 60000L)
    e2e_set_selectize_values(driver, builder("contrast_group1"), e2e_match_available_values("A", choices), timeout = 60000L, multiple = FALSE)
    e2e_set_selectize_values(driver, builder("contrast_group2"), e2e_match_available_values("B", choices), timeout = 60000L, multiple = FALSE)
    e2e_click_input_id(driver, builder("add_contrast"), timeout = 60000L)
    e2e_set_input_and_idle(driver, builder("main_tabs"), "Assign Metadata", timeout = 60000L)
    shot("03-before-save")
    "ready"
}, error = function(e) { emit("drive-error", msg = conditionMessage(e)); step(paste("drive error:", conditionMessage(e))); shot("XX-drive-error"); conditionMessage(e) })

if (identical(result, "ready")) {
    step("SAVE DESIGN click")
    driver$click(selector = e2e_input_selector(e2e_input_id("proteomics", "design", "builder-save_results")))
    started <- Sys.time(); last_shot <- -60; last_probe <- -5; acted <- FALSE; undone <- FALSE; reinstrumented <- FALSE
    repeat {
        later::run_now(timeout = 1)
        elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs"))
        if (!acted && variant %in% c("minimise", "hide") && elapsed >= 30) { window(if (variant == "minimise") "6" else "0"); acted <- TRUE }
        if (!acted && variant == "reload" && elapsed >= 90) { step("renderer reload"); tryCatch(b$Page$reload(), error = function(e) step(paste("reload error", conditionMessage(e)))); acted <- TRUE }
        if (acted && !undone && variant %in% c("minimise", "hide") && !is.null(flags$uniprot_hidden) &&
            difftime(Sys.time(), flags$uniprot_hidden, units = "secs") > 60) { window(if (variant == "minimise") "9" else "5"); undone <- TRUE }
        if (acted && !undone && variant %in% c("minimise", "hide") && elapsed > 1800) { window(if (variant == "minimise") "9" else "5"); undone <- TRUE }
        if (elapsed - last_probe < 5) next
        last_probe <- elapsed
        state <- tryCatch(js(PROBE_JS, timeout = 10), error = function(e) list(probe_error = conditionMessage(e)))
        if (variant == "reload" && acted && !reinstrumented && isTRUE(state$connected)) { emit("page-reinstrumented", result = tryCatch(js(PAGE_JS), error = function(e) conditionMessage(e))); reinstrumented <- TRUE }
        emit("probe", elapsed = round(elapsed, 1), state = state)
        if (elapsed - last_shot >= 60) { shot(sprintf("10-t%05.0f", elapsed)); last_shot <- elapsed }
        if (is.null(flags$overlay) && isTRUE(state$overlay)) { flags$overlay <- Sys.time() }
        if (!is.null(flags$overlay) && is.null(flags$overlay_shot)) { flags$overlay_shot <- TRUE; step("OVERLAY seen"); shot("20-overlay") }
        if (!is.null(flags$overlay) && difftime(Sys.time(), flags$overlay, units = "secs") > 180 && (undone || !acted || variant == "reload")) break
        if (!is.null(flags$uniprot_hidden) && difftime(Sys.time(), flags$uniprot_hidden, units = "mins") > 8 && (undone || !variant %in% c("minimise", "hide"))) break
        if (elapsed > 45 * 60) { step("hard limit reached"); break }
    }
}
shot("99-final")
writeLines(tryCatch(js("JSON.stringify(window.__hr || [])"), error = function(e) "[]"), file.path(out, "page-record.json"))
step(paste("end:", result))
close(events)
if (!identical(result, "ready")) quit(status = 2L)
if (isTRUE(flags$window_failed)) quit(status = 3L)
