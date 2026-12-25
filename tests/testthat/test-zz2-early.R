library(testthat)
# Audit probe (not for merge): Load pressed while the chosen file is truly on its way (a slow line between browser and app).
Sys.setenv(MULTISCHOLAR_E2E_RUV_PANEL = "1")
zzProxy <- "
import socket, sys, threading, time
port, target, ctl = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
def rate():
    try: return float(open(ctl).read().strip() or 0)
    except Exception: return 0
def pump(a, b, up):
    try:
        while True:
            d = a.recv(16384)
            if not d: break
            if up and len(d) > 3000:
                r = rate()
                if r < 0: a.close(); b.close(); return
                if r > 0: time.sleep(len(d) / r)
            b.sendall(d)
    except Exception: pass
    for s in (a, b):
        try: s.shutdown(socket.SHUT_RDWR)
        except Exception: pass
s = socket.socket(); s.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1); s.setsockopt(socket.SOL_SOCKET, socket.SO_RCVBUF, 32768); s.bind(('127.0.0.1', port)); s.listen(64)
while True:
    c, _ = s.accept(); t = socket.create_connection(('127.0.0.1', target)); c.setsockopt(socket.IPPROTO_TCP, socket.TCP_NODELAY, 1); t.setsockopt(socket.IPPROTO_TCP, socket.TCP_NODELAY, 1)
    threading.Thread(target=pump, args=(c, t, True), daemon=True).start(); threading.Thread(target=pump, args=(t, c, False), daemon=True).start()
"
test_that("Load while the file is on its way", {
  skip_if_no_e2e_browser(); omic <- "lipidomics"; dir <- file.path(tempdir(), "zzearly"); dir.create(dir); ctl <- file.path(dir, "rate"); writeLines("0", ctl); py <- file.path(dir, "proxy.py"); writeLines(zzProxy, py); launch <- e2e_launch_spec("run_app"); environment(launch) <- list2env(list(app_project_dir = normalizePath(testthat::test_path("..", ".."))), parent = globalenv()); real <- NULL; px <- NULL; log <- NULL; n <- 0L
  startApp <- function() { if (!is.null(real)) { real$kill_tree(); px$kill() }; n <<- n + 1L; p <- httpuv::randomPort(); q <- httpuv::randomPort(); log <<- file.path(dir, paste0("app", n, ".log"))
    real <<- callr::r_bg(function(launch, p) { options(shiny.testmode = TRUE, multischolar.test_mode = TRUE, shiny.port = p, shiny.host = "127.0.0.1", shiny.launch.browser = FALSE); app <- launch(); shiny::runApp(app, port = p, host = "127.0.0.1", launch.browser = FALSE, test.mode = TRUE) }, list(launch, p), stdout = log, stderr = "2>&1", supervise = TRUE)
    px <<- processx::process$new("python3", c(py, q, p, ctl)); url <- paste0("http://127.0.0.1:", q); zzWait(function() !inherits(try(suppressWarnings(readLines(paste0("http://127.0.0.1:", p), n = 1L)), silent = TRUE), "try-error"), 180, "the app"); cat("app at", p, "proxy", q, "\n"); url }
  env <- environment(e2e_new_app_driver); old <- get("e2e_launch_spec", env); url <- startApp(); assign("e2e_launch_spec", function(...) url, envir = env); withr::defer({ assign("e2e_launch_spec", old, envir = env); real$kill_tree(); px$kill() })
  root <- file.path(tempdir(), "ZZE"); dir.create(root); a <- zz2App(omic, root); set <- list(apply_itsd = FALSE, norm_method = "quantile", ruv_design = "none"); lane <- zzStudy("early", omic, seed = 71L); fid <- a$id("da", "session_archive_standard"); btn <- "lipid-da-load-session"
  watch <- function(d, seconds, tag, until = NULL) { last <- ""; t0 <- Sys.time(); while (as.numeric(difftime(Sys.time(), t0, units = "secs")) < seconds) { x <- d$get_js(sprintf("(function(){var f=document.getElementById(%s); var pb=f.closest('.shiny-input-container').querySelector('.progress'); var b=document.querySelector('[data-testid=%s]'); return JSON.stringify({notes:Array.from(document.querySelectorAll('.shiny-notification')).map(function(e){return e.innerText;}).join(' | '), dialog:Array.from(document.querySelectorAll('.modal-dialog')).map(function(e){return e.innerText;}).join(' | '), bar:pb? pb.innerText+' '+pb.querySelector('.progress-bar').style.width:'', off:b.disabled, clicks:Shiny.shinyapp.$inputValues[%s+':shiny.action'], shown:b.offsetParent!==null, busy:document.documentElement.classList.contains('shiny-busy')});})()", jsonlite::toJSON(fid, auto_unbox = TRUE), btn, jsonlite::toJSON(a$id("da", "load_filtered_session"), auto_unbox = TRUE)))
      x <- gsub("\\s+|\\\\n", " ", x); if (!identical(x, last)) cat(sprintf("   %5.1f s %s\n", as.numeric(difftime(Sys.time(), t0, units = "secs")), x)); last <- x; if (!is.null(until) && grepl(until, x)) break; Sys.sleep(.5) }; cat("   server log: ", paste(utils::tail(grep("Load was pressed|LOAD FILTERED|loaded|Error", readLines(log, warn = FALSE), value = TRUE), 6), collapse = "\n               "), "\n") }
  early <- function(d, file, tag, wait = 3) { zzHead(tag); e2e_switch_workflow_tab(d, omic, "de", timeout = 240000L); zzClear(d); Sys.sleep(9); cat("file", file.size(file), "bytes\n"); writeLines(as.character(file.size(file) / 45), ctl); do.call(d$upload_file, c(stats::setNames(list(file), fid), list(wait_ = FALSE))); Sys.sleep(wait); watch(d, 1, tag); cat("-- press\n"); d$get_js(sprintf("document.querySelector('[data-testid=%s]').click(); true", btn)); watch(d, 120, tag, "bar:?.*Upload complete"); cat("-- the file has arrived; does the earlier press do anything?\n"); watch(d, 25, tag); writeLines("0", ctl); cat("input now:", tryCatch(d$get_value(input = fid)$name, error = function(e) conditionMessage(e)), "\n") }
  again <- function(d, tag) { zzClear(d); Sys.sleep(1); e2e_click_testid(d, btn, timeout = 240000L); watch(d, 60, tag, "loaded[.] Next|Load it|not loaded|already open"); if (nzchar(trimws(zzText(d, ".modal-dialog")))) { for (b in c("confirm_load_session", "confirm_replace_session")) zzClick(d, a$id("da", b)); watch(d, 60, tag, "loaded[.] Next") }; e2e_wait_for_idle(d, timeout = 240000L) }
  d <- a$fresh("ZZs1"); a$import(d, lane); a$norm(d, set, 0.5); E <- a$export(d, "ZZs1"); keep <- file.path(dir, basename(E)); file.copy(E, keep); cat("DA ran", a$run(d, 0.1, 0.3), "\n"); t1 <- zzTables(a$paths("ZZs1")$da_output_dir); try(e2e_stop_driver(d), silent = TRUE)
  url <- startApp(); d <- a$fresh("ZZs2"); early(d, keep, "a new, empty project"); again(d, "pressed again after the upload"); cat("DA ran", a$run(d, 0.1, 0.3), "\n"); zzSameTables(t1, zzTables(a$paths("ZZs2")$da_output_dir), "after an early press")
  early(d, keep, "the finished project, at once", .3); try(a$report(d, lane, "ZZs2")); early(d, keep, "the finished project after Save, Copy and the report")
  zzHead("the lane's own way: the page holds the request for 20 s"); zzClear(d); Sys.sleep(9); d$get_js("window.msrSend = XMLHttpRequest.prototype.send; XMLHttpRequest.prototype.send = function(body) { var request = this; if (body instanceof Blob) { window.msrHeld=(window.msrHeld||0)+1; setTimeout(function() { window.msrSend.call(request, body); }, 20000); } else { window.msrSend.apply(request, arguments); } }; true")
  r <- tryCatch(d$get_js(sprintf("$(document.getElementById(%s)).trigger('change'); document.querySelector('[data-testid=%s]').click(); 'files '+document.getElementById(%s).files.length+' held '+window.msrHeld", jsonlite::toJSON(fid, auto_unbox = TRUE), btn, jsonlite::toJSON(fid, auto_unbox = TRUE))), error = function(e) conditionMessage(e)); cat("the call gave:", r, "\n"); watch(d, 60, "lane"); cat("held:", d$get_js("''+window.msrHeld"), "\n"); d$get_js("XMLHttpRequest.prototype.send = window.msrSend; true")
  zzHead("the line breaks during the upload"); zzClear(d); Sys.sleep(9); writeLines("200000", ctl); do.call(d$upload_file, c(stats::setNames(list(keep), fid), list(wait_ = FALSE))); Sys.sleep(5); writeLines("-1", ctl); watch(d, 20, "broken"); writeLines("0", ctl); d$get_js(sprintf("document.querySelector('[data-testid=%s]').click(); true", btn)); watch(d, 15, "press after a broken upload"); do.call(d$upload_file, c(stats::setNames(list(keep), fid), list(wait_ = FALSE))); Sys.sleep(8); again(d, "chosen again")
  cat("\n-- server log --\n", utils::tail(grep("session|pload|Error", readLines(log, warn = FALSE), value = TRUE), 40), sep = "\n"); try(e2e_stop_driver(d), silent = TRUE); expect_true(TRUE)
})
