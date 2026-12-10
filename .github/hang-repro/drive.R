# Drives the running application as the tester did (proteomics, project setup, import with "Mixed species FASTA",
# organism confirmed, design A/B with contrast A-B, Save Design) in headless Chrome, and records what the browser saw:
# every CDP websocket event (created, handshake, frames with size and first bytes, closed, frame errors), console and
# exception events, the page's own record (socket close code and reason, shiny:message keys, modal shown/hidden,
# the disconnect overlay), a probe every 5 s, whether R answers HTTP, and screenshots every 60 s.
# usage: Rscript --vanilla drive.R <port> <data dir> <out dir> <minutes to observe after the save completes> <hard limit minutes>
args <- commandArgs(trailingOnly = TRUE)
port <- args[[1L]]; data_dir <- args[[2L]]; out <- args[[3L]]
observe_after <- as.numeric(args[[4L]]); hard_limit <- as.numeric(args[[5L]])
dir.create(out, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages({ library(testthat); library(shinytest2) })
source("tests/testthat/helper-e2e-browser.R")

events <- file(file.path(out, "browser-events.jsonl"), open = "w")
now_ms <- function() round(as.numeric(Sys.time()) * 1000)
emit <- function(kind, ...) {
    line <- tryCatch(jsonlite::toJSON(list(t = now_ms(), kind = kind, ...), auto_unbox = TRUE, null = "null",
        force = TRUE), error = function(e) jsonlite::toJSON(list(t = now_ms(), kind = kind, emit_error = conditionMessage(e)),
        auto_unbox = TRUE))
    writeLines(line, events); flush(events)
}
step <- function(msg) { emit("step", msg = msg); cat(format(Sys.time(), "%H:%M:%OS3"), "STEP", msg, "\n"); flush(stdout()) }
safe <- function(f) function(x) tryCatch(f(x), error = function(e) emit("callback-error", msg = conditionMessage(e)))
argtext <- function(a) { v <- a$value; if (is.null(v)) v <- a$description; if (is.null(v)) "" else paste(as.character(unlist(v)), collapse = " ") }

cdp_setup <- function(b) {
    b$Network$enable()
    b$Network$webSocketCreated(callback_ = safe(function(x) emit("ws-created", id = x$requestId, url = x$url)))
    b$Network$webSocketHandshakeResponseReceived(callback_ = safe(function(x)
        emit("ws-handshake", id = x$requestId, status = x$response$status)))
    b$Network$webSocketClosed(callback_ = safe(function(x) emit("ws-closed", id = x$requestId, cdp_ts = x$timestamp)))
    b$Network$webSocketFrameError(callback_ = safe(function(x) emit("ws-frame-error", id = x$requestId, msg = x$errorMessage)))
    b$Network$webSocketFrameReceived(callback_ = safe(function(x) {
        p <- x$response$payloadData
        emit("ws-recv", id = x$requestId, opcode = x$response$opcode, bytes = nchar(p, type = "bytes"), head = substr(p, 1, 200))
    }))
    b$Network$webSocketFrameSent(callback_ = safe(function(x) {
        p <- x$response$payloadData
        emit("ws-sent", id = x$requestId, opcode = x$response$opcode, bytes = nchar(p, type = "bytes"), head = substr(p, 1, 200))
    }))
    b$Network$loadingFailed(callback_ = safe(function(x)
        emit("net-failed", id = x$requestId, err = x$errorText, canceled = isTRUE(x$canceled))))
    b$Runtime$consoleAPICalled(callback_ = safe(function(x)
        emit("console", type = x$type, text = substr(paste(vapply(x$args, argtext, ""), collapse = " "), 1, 2000))))
    b$Runtime$exceptionThrown(callback_ = safe(function(x)
        emit("exception", text = x$exceptionDetails$text, desc = substr(x$exceptionDetails$exception$description %||% "", 1, 2000))))
    b$Log$enable()
    b$Log$entryAdded(callback_ = safe(function(x) emit("log", level = x$entry$level, src = x$entry$source,
        text = substr(x$entry$text %||% "", 1, 2000), url = x$entry$url %||% "")))
    b$Inspector$enable()
    b$Inspector$targetCrashed(callback_ = safe(function(x) emit("target-crashed")))
    b$Inspector$detached(callback_ = safe(function(x) emit("inspector-detached", reason = x$reason)))
    emit("cdp-ready")
}
# The CDP listeners go on before the page is opened, so the Shiny socket is observed from its creation.
original_init_log <- shinytest2:::app_init_browser_log
utils::assignInNamespace("app_init_browser_log", function(self, private, options) {
    original_init_log(self, private, options)
    cdp_setup(private$chromote_session)
}, ns = "shinytest2")

PAGE_JS <- "
(function(){
  if (window.__hr) return 'already';
  window.__hr = [];
  function rec(kind, data){ var e = {t: Date.now(), kind: kind, data: data || {}}; window.__hr.push(e);
    try { console.log('HR ' + JSON.stringify(e)); } catch (err) {} }
  var s = Shiny.shinyapp.$socket;
  rec('instrumented', {readyState: s && s.readyState, url: s && s.url});
  s.addEventListener('close', function(e){ rec('ws-close-event', {code: e.code, reason: e.reason, wasClean: e.wasClean}); });
  s.addEventListener('error', function(e){ rec('ws-error-event', {}); });
  $(document).on('shiny:disconnected', function(){ rec('shiny:disconnected', {}); });
  $(document).on('shiny:message', function(ev){ var m = ev.message || {}; var info = {keys: Object.keys(m)};
    if (m.modal) info.modal = m.modal.type; if (m.custom) info.custom = Object.keys(m.custom);
    if (m.notification) info.notification = m.notification.type; rec('shiny:message', info); });
  $(document).on('shown.bs.modal', function(ev){ rec('modal-shown', {title: $(ev.target).find('.modal-title').text()}); });
  $(document).on('hidden.bs.modal', function(ev){ rec('modal-hidden', {title: $(ev.target).find('.modal-title').text()}); });
  new MutationObserver(function(){ var o = document.getElementById('shiny-disconnected-overlay');
    if (o && !window.__hrOverlay) { window.__hrOverlay = Date.now(); rec('overlay-appeared', {}); } })
    .observe(document.body, {childList: true});
  window.addEventListener('error', function(e){ rec('window-error', {message: e.message, src: e.filename, line: e.lineno}); });
  window.addEventListener('unhandledrejection', function(e){ rec('unhandled-rejection', {reason: String(e.reason)}); });
  return 'ok';
})()"
PROBE_JS <- "
(function(){
  var s = window.Shiny && Shiny.shinyapp && Shiny.shinyapp.$socket;
  var modals = Array.from(document.querySelectorAll('.modal.show'));
  return {
    connected: !!(window.Shiny && Shiny.shinyapp && Shiny.shinyapp.isConnected()),
    readyState: s ? s.readyState : null,
    overlay: !!document.getElementById('shiny-disconnected-overlay'),
    modals: modals.map(function(m){ var t = m.querySelector('.modal-title'); return t ? t.textContent : '(untitled)'; }),
    backdrops: document.querySelectorAll('.modal-backdrop').length,
    busy: document.documentElement.classList.contains('shiny-busy'),
    progress: (document.getElementById('uniprot_progress_text') || {}).textContent || null,
    notifications: Array.from(document.querySelectorAll('.shiny-notification')).map(function(n){ return n.textContent.trim().slice(0, 160); }),
    hr: (window.__hr || []).length
  };
})()"

shot <- function(b, name) tryCatch({
    data <- b$Page$captureScreenshot(format = "png", timeout_ = 20)$data
    writeBin(jsonlite::base64_dec(data), file.path(out, sprintf("%s.png", name)))
    emit("screenshot", name = name)
}, error = function(e) emit("screenshot-failed", name = name, msg = conditionMessage(e)))
r_answers <- function() tryCatch({
    h <- curl::new_handle(timeout = 3, connecttimeout = 2)
    curl::curl_fetch_memory(sprintf("http://127.0.0.1:%s/", port), handle = h)$status_code
}, error = function(e) paste("no answer:", conditionMessage(e)))

url <- sprintf("http://127.0.0.1:%s/", port)
step(paste("open", url))
driver <- AppDriver$new(url, name = "hang-repro", load_timeout = 300000, timeout = 60000, width = 1440, height = 1100,
    check_names = FALSE)
b <- driver$get_chromote_session()
emit("page-instrumented", result = b$Runtime$evaluate(PAGE_JS, returnByValue = TRUE)$result$value)

# Variant `netchange` (hypothesis: a host network change closes the page's loopback websocket): an idle session after
# project setup, then a dummy interface added with an address, then removed, each watched for 90 s; nothing else.
if (grepl("netchange", Sys.getenv("HANG_VARIANT"))) {
    watch <- function(label, seconds) {
        step(label); until <- Sys.time() + seconds
        while (Sys.time() < until) {
            later::run_now(timeout = 1)
            state <- tryCatch(b$Runtime$evaluate(PROBE_JS, returnByValue = TRUE, timeout_ = 10)$result$value,
                error = function(e) list(probe_error = conditionMessage(e)))
            emit("probe", label = label, state = state)
            if (isTRUE(state$overlay)) { step(paste("OVERLAY seen during:", label)); shot(b, paste0("20-overlay-", gsub("[^a-z]", "", label))); return(TRUE) }
            Sys.sleep(2)
        }
        FALSE
    }
    sh <- function(command) { out <- suppressWarnings(system(paste(command, "2>&1"), intern = TRUE)); emit("shell", command = command, out = out); step(paste("$", command, paste(out, collapse = " | "))) }
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 120000L)
    e2e_select_omics(driver, "proteomics", timeout = 60000L)
    project <- file.path(out, "project"); dir.create(project, showWarnings = FALSE)
    e2e_complete_project_setup(driver, "hangrepro", project, timeout = 60000L)
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 120000L)
    shot(b, "01-idle-before")
    closed <- watch("control: idle, no change", 90)
    if (!closed) { sh("sudo ip link add hr0 type dummy"); sh("sudo ip link set hr0 up"); sh("sudo ip addr add 10.123.0.1/24 dev hr0"); closed <- watch("after address added", 90) }
    if (!closed) { sh("sudo ip addr del 10.123.0.1/24 dev hr0"); sh("sudo ip link del hr0"); closed <- watch("after address removed", 90) }
    shot(b, "99-final")
    writeLines(tryCatch(b$Runtime$evaluate("JSON.stringify(window.__hr || [])", returnByValue = TRUE)$result$value, error = function(e) "[]"),
        file.path(out, "page-record.json"))
    step(paste("end netchange: closed =", closed)); close(events); quit(save = "no", status = 0L)
}

result <- tryCatch({
    step("home: proteomics tile and project setup")
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 120000L)
    e2e_select_omics(driver, "proteomics", timeout = 60000L)
    project <- file.path(out, "project"); dir.create(project, showWarnings = FALSE)
    e2e_complete_project_setup(driver, "hangrepro", project, timeout = 60000L)
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 120000L)
    imp <- function(x) e2e_input_id("proteomics", "import", x)
    if (grepl("revisit", Sys.getenv("HANG_VARIANT"))) {
        # The tester's path (R log lines 72-149): mixed species ticked, back to Home, the tile deselected and selected
        # again, the project set up a second time in another folder; the module's UI is rendered again each time.
        step("revisit: tick mixed species, Home, tile off and on, second project setup")
        e2e_set_input(driver, imp("mixed_species_fasta"), TRUE, timeout = 60000L)
        driver$run_js("$('a[data-value=\"home\"]').first().click();")
        e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
        e2e_click_testid(driver, "tile-proteomics", timeout = 60000L)
        e2e_click_testid(driver, "tile-proteomics", timeout = 60000L)
        project2 <- file.path(out, "project2"); dir.create(project2, showWarnings = FALSE)
        e2e_complete_project_setup(driver, "hangrepro", project2, timeout = 60000L)
        e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 120000L)
        shot(b, "00-after-revisit")
    }

    step("import: upload report and FASTA, DIA-NN, mixed species FASTA")
    e2e_upload_file(driver, imp("search_results_standard"), file.path(data_dir, "HR6-report.parquet"), timeout = 900000L)
    e2e_upload_file(driver, imp("fasta_file_standard"), file.path(data_dir, "human_yeast_ecoli.fasta"), timeout = 900000L)
    e2e_set_input(driver, imp("format_override"), "diann", timeout = 60000L)
    e2e_set_input(driver, imp("mixed_species_fasta"), TRUE, timeout = 60000L)
    shot(b, "01-before-import")
    step("import: process")
    driver$click(selector = e2e_selector("prot-import-process"))
    driver$wait_for_js(sprintf("document.getElementById(%s) !== null", jsonlite::toJSON(imp("confirm_organism"), auto_unbox = TRUE)),
        timeout = 1800000L)
    shot(b, "02-organism-modal")
    chosen <- b$Runtime$evaluate(sprintf("(function(){var c=document.querySelector('[name=%s]:checked');return c?c.value:null;})()",
        jsonlite::toJSON(imp("selected_organism"), auto_unbox = TRUE)), returnByValue = TRUE)$result$value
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
        runs <- e2e_match_available_values(paste0(group, "_", 1:3), available)
        e2e_set_selectize_values(driver, builder("selected_runs"), runs, timeout = 60000L)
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
    shot(b, "03-before-save")
    "ready"
}, error = function(e) { emit("drive-error", msg = conditionMessage(e)); shot(b, "XX-drive-error"); conditionMessage(e) })

if (identical(result, "ready")) {
    step("SAVE DESIGN click")
    driver$click(selector = e2e_input_selector(e2e_input_id("proteomics", "design", "builder-save_results")))
    started <- Sys.time(); last_shot <- -60; last_http <- -30; last_probe <- -5; done_at <- NULL; overlay_at <- NULL
    repeat {
        later::run_now(timeout = 1)
        elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs"))
        if (elapsed - last_probe < 5) next
        last_probe <- elapsed
        state <- tryCatch(b$Runtime$evaluate(PROBE_JS, returnByValue = TRUE, timeout_ = 10)$result$value,
            error = function(e) list(probe_error = conditionMessage(e)))
        if (elapsed - last_http >= 30) { state$r_http <- r_answers(); last_http <- elapsed }
        emit("probe", elapsed = round(elapsed, 1), state = state)
        if (elapsed - last_shot >= 60) { shot(b, sprintf("10-t%05.0f", elapsed)); last_shot <- elapsed }
        if (is.null(overlay_at) && isTRUE(state$overlay)) { overlay_at <- Sys.time(); step("OVERLAY seen"); shot(b, "20-overlay") }
        if (is.null(done_at) && any(grepl("saved successfully", unlist(state$notifications)))) { done_at <- Sys.time(); step("save finished (notification)"); shot(b, "21-saved") }
        if (!is.null(overlay_at) && difftime(Sys.time(), overlay_at, units = "secs") > 120) break
        if (!is.null(done_at) && difftime(Sys.time(), done_at, units = "mins") > observe_after) break
        if (elapsed > hard_limit * 60) { step("hard limit reached"); break }
    }
}
shot(b, "99-final")
hr <- tryCatch(b$Runtime$evaluate("JSON.stringify(window.__hr || [])", returnByValue = TRUE)$result$value, error = function(e) "[]")
writeLines(hr, file.path(out, "page-record.json"))
logs <- tryCatch(driver$get_logs(), error = function(e) NULL)
if (!is.null(logs)) utils::write.table(as.data.frame(logs), file.path(out, "appdriver-logs.tsv"), sep = "\t", row.names = FALSE, quote = TRUE)
step(paste("end:", result))
close(events)
