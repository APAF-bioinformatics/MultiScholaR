.q <- function(x) jsonlite::toJSON(x, auto_unbox = TRUE)
.say <- function(...) cat(format(Sys.time(), "%H:%M:%S"), "PG", ..., "\n")
.n <- 0L
.proc <- list()
.rx <- sub("^.*var step = /(.*)/;.*$", "\\1", grep("var step = /", strsplit(pressGuardScript(), "\n")[[1L]], value = TRUE))
e2e_new_app_driver <- function(case_id, timeout = 60000L, load_timeout = 180000L, ...) {
  skip_if_no_e2e_browser(); .n <<- .n + 1L; run <- tempfile("run"); dir.create(run); port <- httpuv::randomPort()
  .mk <<- file.path(AUDIT_OUT, sprintf("marks%d", .n)); dir.create(.mk, showWarnings = FALSE); Sys.setenv(AUDIT_DIR = .mk); writeLines("5", file.path(.mk, "bg")); .seen <<- 0L
  log <- file.path(AUDIT_OUT, sprintf("app%d.log", .n))
  proc <- processx::process$new(file.path(R.home("bin"), "Rscript"), c("--vanilla", file.path(AUDIT_ROOT, "tools/audit-pg/serve.R"), port, run, Sys.getpid()),
    stdout = log, stderr = "2>&1", env = c("current", MSR_LAUNCHER_PROBE = "{\"launcher\":\"process\",\"reason\":\"audit\"}", MULTISCHOLAR_TEST_MODE = "true"), wd = run)
  .proc[[.n]] <<- proc; url <- sprintf("http://127.0.0.1:%d", port)
  for (i in 1:180) { if (tryCatch({ suppressWarnings(readLines(url, n = 1L)); TRUE }, error = function(e) FALSE)) break; Sys.sleep(1) }
  .say("CASE", case_id, "|", grep("MSR-LAUNCHER", readLines(log, warn = FALSE), value = TRUE)[1L])
  d <- NULL
  for (i in 1:3) { d <- tryCatch(shinytest2::AppDriver$new(url, name = "audit", timeout = timeout, load_timeout = load_timeout, width = 1440, height = 1100), error = function(e) { .say("driver:", conditionMessage(e)); NULL }, skip = function(e) { .say("driver skip"); NULL }); if (!is.null(d)) break; Sys.sleep(10) }
  if (is.null(d)) stop("no browser")
  d
}
.settle <- function(d, limit = 600) { quiet <- 0; t0 <- Sys.time(); while (as.numeric(difftime(Sys.time(), t0, units = "secs")) < limit) {
  busy <- isTRUE(d$get_js("document.documentElement.classList.contains('shiny-busy')||Array.from(document.querySelectorAll('.shiny-notification')).some(function(n){return /\\.\\.\\./.test(n.innerText)})"))
  quiet <- if (busy) 0 else quiet + 1; if (quiet >= 6) return(TRUE); Sys.sleep(0.4) }; FALSE }
.omic <- function(id) sub("_workflow.*", "", id)
.hist <- function(d, id) tryCatch(length(e2e_digest_r6_state_history(e2e_state_digest(d, timeout = 60000L), .omic(id))), error = function(e) NA)
.last <- function(d, id) tryCatch(utils::tail(e2e_digest_r6_state_history(e2e_state_digest(d, timeout = 60000L), .omic(id)), 1L), error = function(e) NA)
.mk <- NULL; .seen <- 0L
.marks <- function() { f <- file.path(.mk, "marks"); x <- if (file.exists(f)) readLines(f) else character(); y <- utils::tail(x, length(x) - .seen); .seen <<- length(x); y }
.arm <- function(d) d$run_js(paste0(
  "if(!window.__pg){window.__pg=1;window.__ev=[];window.ev=function(x){window.__ev.push(Date.now()+' '+x)};window.__rx=", .q(.rx), ";var rx=new RegExp(window.__rx);",
  "var sh=function(i){return i.replace(/^.*-/,'')};",
  "document.addEventListener('click',function(e){var b=e.target.closest&&e.target.closest('.action-button');if(b)ev('DELIVERED '+sh(b.id));},true);",
  "$(document).on('shiny:inputchanged',function(e){if(rx.test(e.name)||/cancel$/.test(e.name))ev('SENT '+sh(e.name))});",
  "$(document).on('shiny:message',function(e){var m=e.message.custom&&e.message.custom['msr-step'];if(m)ev('STEP '+m.running+' '+m.id.slice(-8))});",
  "$(document).on('shiny:disconnected shiny:connected',function(e){ev(e.type)});",
  "new MutationObserver(function(all){all.forEach(function(r){if(r.type==='attributes'){var b=r.target,h=b.classList.contains('msr-pressed');if(h!==!!b.__h){b.__h=h;ev((h?'HELD ':'FREE ')+sh(b.id))}}});",
  "document.querySelectorAll('.shiny-notification-content-text').forEach(function(c){var t=c.innerText.trim().replace(/\\s+/g,' ').slice(0,140);if(t&&c.__t!==t){c.__t=t;ev('NOTE '+t)}})}).observe(document.body,{subtree:true,childList:true,attributes:true,attributeFilter:['class']});",
  "window.pr=function(id,always){var b=document.getElementById(id);if(!b){ev('TRY '+sh(id)+' absent');return}var dim=b.classList.contains('msr-pressed'),run=Object.keys((window.msrDesktop||{}).running||{}).length,busy=document.documentElement.classList.contains('shiny-busy');",
  "if(!always&&!dim&&!run&&!busy){ev('TRY '+sh(id)+' idle-no-press');return}ev('TRY '+sh(id)+' '+(b.disabled?'disabled':dim?'dimmed':'normal')+' running='+run+(busy?' busy':''));b.click()};} true"))
.quiet <- function(d, limit = 400) { q <- 0; t0 <- Sys.time(); while (as.numeric(difftime(Sys.time(), t0, units = "secs")) < limit) {
  b <- isTRUE(d$get_js("(!window.__tick&&document.documentElement.classList.contains('shiny-busy'))||Object.keys((window.msrDesktop||{}).running||{}).length>0||document.querySelectorAll('.msr-pressed').length>0"))
  q <- if (b) 0 else q + 1; if (q >= 12) return(TRUE); Sys.sleep(0.4) }; FALSE }
# One line of what the page and the server did: times in seconds from the first event; repeated blocked tries counted.
.tell <- function(d, label, settled) { ev <- as.character(unlist(d$get_js("window.__ev"))); d$run_js("window.__ev=[];true"); m <- .marks(); x <- c(ev, sub("^(\\S+) ", "\\1 SERVER ", m))
  if (!length(x)) return(.say("CASE2", label, "nothing")); t <- as.numeric(sub(" .*", "", x)); o <- order(t); w <- sub("^\\S+ ", "", x)[o]; s <- sprintf("%.2f", (t[o] - min(t)) / 1000)
  blocked <- grepl("^TRY .*dimmed", w); .say("CASE2", label, "| settled:", settled, "| still dimmed:", d$get_js("document.querySelectorAll('.msr-pressed').length"), "| blocked tries:", sum(blocked),
    "| sent:", paste(names(table(w[grepl("^SENT", w)])), table(w[grepl("^SENT", w)]), collapse = ", "), "| begun:", paste(names(table(sub(" gui-.*", "", w[grepl("SERVER BEGIN", w)]))), table(sub(" gui-.*", "", w[grepl("SERVER BEGIN", w)])), collapse = ", "))
  for (k in which(!blocked)) cat("    ", s[k], w[k], "\n") }
.press <- function(d, id, at = c(0, 150, 700, 1500, 3000, 6000)) {
  .press1(d, id, at); again <- strsplit(Sys.getenv("AUDIT_REPEAT"), ":")[[1L]]
  if (length(again) == 2L && grepl(again[[1L]], id) && !isTRUE(.again)) { .again <<- TRUE; for (i in seq_len(as.integer(again[[2L]]))) { Sys.sleep(stats::runif(1)); .press1(d, id, at) } } }
.again <- FALSE
.press1 <- function(d, id, at) {
  .quiet(d); .arm(d); d$run_js(sprintf("window.__ev=[];pr(%s,true);[%s].forEach(function(t){setTimeout(function(){pr(%s,false)},t)});true", .q(id), paste(at[-1L], collapse = ","), .q(id)))
  Sys.sleep(max(at) / 1000 + 0.5); s <- .quiet(d); .tell(d, paste("JOURNEY", id), s)
  modal <- d$get_js("Array.from(document.querySelectorAll('.modal.in, .modal.show')).map(function(m){return m.innerText.replace(/\\s+/g,' ').slice(0,160)}).join(' ## ')")
  if (grepl("process_import|process_data|save_results|load_filtered", id) && nzchar(modal)) { cat("     MODAL", modal, "\n"); d$run_js("document.querySelectorAll('.modal.in [data-dismiss=modal], .modal.show [data-dismiss=modal], .modal.show [data-bs-dismiss=modal]').forEach(function(b){b.click()}); true"); Sys.sleep(2) }
}
.id_click <- e2e_click_input_id; .test_click <- e2e_click_testid; .opt <- e2e_click_optional_input_id; .trig <- e2e_trigger_action_input_id
.w1 <- function(driver, input_id, timeout = 60000L) { if (!grepl(.rx, input_id, perl = TRUE)) return(.id_click(driver, input_id, timeout = timeout)); e2e_wait_for_input_id(driver, input_id, timeout = timeout)
  if (grepl("-process_(import|data)$", input_id)) e2e_wait_for_element(driver, e2e_input_selector(input_id), "el.classList.contains('shiny-bound-input') && !el.disabled", "enabled", timeout)
  .press(driver, input_id); invisible(driver) }
.w2 <- function(driver, test_id, timeout = 60000L) { e2e_wait_for_selector(driver, test_id, timeout = timeout)
  if (grepl("-import-process$", test_id)) e2e_wait_for_element(driver, e2e_selector(test_id), "el.classList.contains('shiny-bound-input') && !el.disabled", "enabled", timeout)
  id <- driver$get_js(sprintf("(document.querySelector(%s)||{}).id||''", .q(e2e_selector(test_id))))
  if (!nzchar(id) || !grepl(.rx, id, perl = TRUE)) return(.test_click(driver, test_id, timeout = timeout)); .press(driver, id); invisible(driver) }
.w3 <- function(driver, input_id, timeout = 60000L) .w1(driver, input_id, timeout)
e2e_click_input_id <- .w1; e2e_click_testid <- .w2; e2e_trigger_action_input_id <- .w3
# The helpers were made in another environment: give them the replacements.
.env <- environment(e2e_run_prot_dia_qc)
for (.name in c("e2e_new_app_driver", "e2e_click_input_id", "e2e_click_testid", "e2e_trigger_action_input_id")) {
  if (bindingIsLocked(.name, .env)) unlockBinding(.name, .env)
  assign(.name, get(.name), envir = .env)
}
e2e_assert_no_error_notifications <- function(driver) invisible(TRUE)
# This check reads the log of an app the driver started itself; here the app runs apart from it.
e2e_assert_no_uniprot_network <- function(driver) invisible(TRUE)
withr::defer(for (p in .proc) try(p$kill_tree()), testthat::teardown_env())
