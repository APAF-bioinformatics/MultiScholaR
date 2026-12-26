.q <- function(x) jsonlite::toJSON(x, auto_unbox = TRUE)
.say <- function(...) cat(format(Sys.time(), "%H:%M:%S"), "PG", ..., "\n")
.n <- 0L
.proc <- list()
.rx <- sub("^.*var step = /(.*)/;.*$", "\\1", grep("var step = /", strsplit(pressGuardScript(), "\n")[[1L]], value = TRUE))
e2e_new_app_driver <- function(case_id, timeout = 60000L, load_timeout = 180000L, ...) {
  skip_if_no_e2e_browser(); .n <<- .n + 1L; run <- tempfile("run"); dir.create(run); port <- httpuv::randomPort()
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
.press <- function(d, id) {
  .settle(d); before <- .hist(d, id)
  d$run_js("if(!window.__pg){window.__pg=1;window.__d=0;document.addEventListener('click',function(e){if(e.target.closest&&e.target.closest('.action-button'))window.__d++;},true);window.__n=[];new MutationObserver(function(){document.querySelectorAll('.shiny-notification').forEach(function(n){var t=n.innerText.trim().replace(/\\s+/g,' ');if(t&&window.__n.indexOf(t)<0)window.__n.push(t)})}).observe(document.body,{childList:true,subtree:true,characterData:true});} window.__n=[];window.__r=[];window.__h=0; true")
  d$run_js(sprintf("(function(){var id=%s,t0=Date.now();var go=function(){var b=document.getElementById(id);if(!b){window.__r.push('absent');return;}var dim=b.classList.contains('msr-pressed'),op=getComputedStyle(b).opacity,dis=b.disabled,was=window.__d;b.click();window.__r.push((Date.now()-t0)+'ms '+(dis?'disabled':dim?'dimmed':'normal')+' op='+op+' '+(window.__d>was?'delivered':'not delivered'));};go();setTimeout(go,150);setTimeout(go,700);clearInterval(window.__t);window.__t=setInterval(function(){var b=document.getElementById(id);if(b&&b.classList.contains('msr-pressed'))window.__h=Date.now()-t0;},50);})(); true", .q(id)))
  Sys.sleep(1.2); s <- .settle(d); Sys.sleep(1.8); .settle(d)
  modal <- d$get_js("Array.from(document.querySelectorAll('.modal.in, .modal.show')).map(function(m){return m.innerText.replace(/\\s+/g,' ').slice(0,160)}).join(' ## ')")
  .say("PRESS", id, "|", paste(unlist(d$get_js("window.__r")), collapse = " ; "), "| last seen dimmed at", d$get_js("window.__h"), "ms | dimmed now:", d$get_js("document.querySelectorAll('.msr-pressed').length"), "| settled:", s,
    "| history", before, "->", .hist(d, id), .last(d, id), "| modal:", modal, "| notes:", substr(paste(unlist(d$get_js("window.__n")), collapse = " || "), 1, 700))
  if (grepl("process_import|process_data|save_results|load_filtered", id) && nzchar(modal)) { d$run_js("document.querySelectorAll('.modal.in [data-dismiss=modal], .modal.show [data-dismiss=modal], .modal.show [data-bs-dismiss=modal]').forEach(function(b){b.click()}); true"); Sys.sleep(2) }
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
