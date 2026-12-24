# audit of "Start another project". Rscript tests/ux-audit/chain-probe.R <app|installed>. Records what is seen; asserts nothing.
kind <- commandArgs(trailingOnly = TRUE)[[1L]]; only <- commandArgs(trailingOnly = TRUE)[-1L]; out <- file.path("ux-out", paste0("chain-", kind)); dir.create(out, recursive = TRUE, showWarnings = FALSE); out <- normalizePath(out)
Sys.setenv(MULTISCHOLAR_E2E_ARTIFACT_DIR = file.path(out, "failure-artifacts"))
suppressMessages(pkgload::load_all(".", quiet = TRUE, export_all = TRUE, helpers = FALSE))
h <- new.env(parent = asNamespace("MultiScholaR"))
for (f in c("helper-e2e-manifest.R", "helper-e2e-browser.R", "helper-gui-entry.R", "helper-e2e-enrichment-doubles.R")) sys.source(file.path("tests/testthat", f), envir = h)
for (f in c("capture.R", "journeys.R")) sys.source(file.path("tests/ux-capture", f), envir = globalenv())
source("tests/ux-audit/sig.R"); .ux$active <- FALSE
t00 <- Sys.time(); say <- function(...) { l <- paste0(sprintf("[%5.0f] ", as.numeric(difftime(Sys.time(), t00, units = "secs"))), ...); cat(l, "\n"); cat(l, "\n", file = file.path(out, "probe.txt"), append = TRUE) }
mon <- file.path(out, "monitor.jsonl"); flag <- file.path(out, "gc.flag"); package <- normalizePath(".")
monitor <- sprintf('local({ start_options <- options(); tick <- function() { try({
  if (file.exists("%2$s")) { gc(full = TRUE); unlink("%2$s") }
  kids <- tryCatch(ps::ps_children(recursive = TRUE), error = function(e) list())
  now <- options(); changed <- names(now)[!vapply(names(now), function(n) identical(now[[n]], start_options[[n]]), NA)]
  cat(jsonlite::toJSON(list(t = as.numeric(Sys.time()), pid = Sys.getpid(), rss = unname(ps::ps_memory_info()[["rss"]]) / 2^20, globals = setdiff(ls(.GlobalEnv, all.names = TRUE), "monitor"),
    kids = lapply(kids, function(k) tryCatch(paste(ps::ps_pid(k), paste(utils::tail(ps::ps_cmdline(k), 3), collapse = " ")), error = function(e) "gone")), wd = getwd(), options = changed), auto_unbox = TRUE), "\\n", sep = "", file = "%1$s", append = TRUE) }, silent = TRUE)
  later::later(tick, 0.5) }; tick() })', mon, flag)
look <- function() { x <- tryCatch(utils::tail(readLines(mon, warn = FALSE), 1L), error = function(e) character()); if (length(x)) jsonlite::fromJSON(x, simplifyVector = TRUE) else NULL }
memory <- function(where) { file.create(flag); Sys.sleep(4); m <- look(); say("MEM ", where, ": ", round(m$rss), " MiB; globals: ", paste(m$globals, collapse = ","), "; children ", length(m$kids), " ", substr(paste(m$kids, collapse = " ; "), 1, 300), "; options changed: ", paste(m$options, collapse = ",")) }
installed_process <- NULL
new_driver <- function(name) {
  unlink(mon)
  if (kind == "app") {
    h$e2e_launch_spec <- function(launch_surface = "run_app") {
      launch <- function() { setwd(app_root); options(warn = 0, multischolar.test_mode = TRUE, MultiScholaR.ruv_design_panel = FALSE)
        pkgload::load_all(export_all = FALSE, helpers = FALSE, attach_testthat = FALSE); eval(parse(text = monitor), new.env()); run_app(test_mode = TRUE) }
      environment(launch) <- list2env(list(app_root = package, monitor = monitor), parent = globalenv()); launch
    }
    for (i in 1:3) { d <- tryCatch(h$e2e_new_app_driver(name, launch_surface = "run_app", timeout = 90000L, load_timeout = 300000L), error = function(e) { message(conditionMessage(e)); NULL }); if (!is.null(d)) return(d); Sys.sleep(15) }
    stop("no driver")
  }
  port <- httpuv::randomPort(); root <- tempfile("run-"); dir.create(root)
  code <- c(monitor, "options(multischolar.test_mode = TRUE, shiny.testmode = TRUE, MultiScholaR.ruv_design_panel = FALSE)",
    sprintf("MultiScholaR:::runPackagedApplication(c('%d', '%s', '%d'))", port, root, Sys.getpid()))
  script <- tempfile(fileext = ".R"); writeLines(code, script)
  installed_process <<- processx::process$new(file.path(R.home("bin"), "Rscript"), script, stdout = file.path(out, paste0(name, "-stdout.log")), stderr = file.path(out, paste0(name, "-stderr.log")), wd = root,
    env = c("current", MSR_LAUNCHER_PROBE = '{"launcher":"process","reason":"audit"}'))
  for (i in 1:120) { Sys.sleep(1); if (!inherits(try(suppressWarnings(readLines(sprintf("http://127.0.0.1:%d", port), n = 1L)), silent = TRUE), "try-error")) break }
  say("installed launcher: ", paste(grep("MSR-LAUNCHER", readLines(file.path(out, paste0(name, "-stdout.log")), warn = FALSE), value = TRUE), collapse = " "))
  shinytest2::AppDriver$new(sprintf("http://127.0.0.1:%d", port), name = name, width = 1440L, height = 1100L, load_timeout = 180000L, timeout = 90000L)
}
js <- function(d, code) tryCatch(d$get_js(code), error = function(e) paste("JSERR", conditionMessage(e)))
wait <- function(d, code, s = 60) { t0 <- Sys.time(); repeat { if (isTRUE(js(d, code))) return(TRUE); if (difftime(Sys.time(), t0, units = "secs") > s) return(FALSE); Sys.sleep(0.25) } }
modal <- "(document.getElementById('shiny-modal')||{innerText:''}).innerText.replace(/\\s+/g,' ')"
notes <- "Array.from(document.querySelectorAll('.shiny-notification')).map(function(n){return n.innerText.replace(/\\s+/g,' ').trim();}).join(' || ')"
png <- function(d, n) tryCatch(d$get_screenshot(file.path(out, paste0(n, ".png")), selector = "viewport"), error = function(e) NULL)
home <- function(d) { js(d, "(document.querySelector('.sidebar-menu a[data-value=\"home\"]').click(),true)"); Sys.sleep(1.5) }
ask <- function(d) { js(d, "(document.getElementById('start_analysis').click(),true)"); ok <- wait(d, "!!document.getElementById('start_other_project')", 90); Sys.sleep(1); ok }
fresh <- function(d) { ok <- wait(d, "!window.audOld && !!(window.Shiny&&Shiny.shinyapp&&Shiny.shinyapp.isConnected()) && !!document.getElementById('msr-announce')", 240)
  Sys.sleep(5); d$run_js(paste(readLines(system.file("internal", "js", "shiny-tracer.js", package = "shinytest2")), collapse = "\n")); Sys.sleep(1)
  d$.__enclos_env__$private$shiny_test_url <- d$get_chromote_session()$Runtime$evaluate("Shiny.shinyapp.getTestSnapshotBaseUrl({fullUrl: true})", returnByValue = TRUE)$result$value
  say("fresh page: ", ok, " | box seen: ", js(d, "sessionStorage.getItem('audBox')"), " | tiles selected ", js(d, "document.querySelectorAll('.omic-selection-box.selected').length"), " | modal '", js(d, modal), "' | notes '", js(d, notes), "' | home text: ", js(d, "document.getElementById('home_project').innerText"), " | log: ", substr(js(d, "(document.getElementById('log_terminal_output')||document.getElementById('log-content-wrapper')||{innerText:''}).textContent"), 1, 400)); ok }
other <- function(d, double = TRUE) { js(d, "(window.audOld=true,sessionStorage.removeItem('audBox'),new MutationObserver(function(){if(document.getElementById('msr-disconnect-box'))sessionStorage.setItem('audBox','shown');}).observe(document.body,{childList:true}),true)")
  js(d, if (double) "(function(){var b=document.getElementById('start_other_project');b.click();b.click();return true;})()" else "(document.getElementById('start_other_project').click(),true)"); fresh(d) }
snap <- function(d, omic) jsonlite::fromJSON(js(d, sprintf("(function(){var p=document.getElementById('shiny-tab-%s_tab');var c=p.cloneNode(true);var i=Array.from(p.querySelectorAll('input,select,textarea')).filter(function(e){return e.id;}).map(function(e){return 'INPUT '+e.id+'='+(e.type==='checkbox'||e.type==='radio'?e.checked:e.value);});var t=[];var w=document.createTreeWalker(p,NodeFilter.SHOW_TEXT);while(w.nextNode()){var s=w.currentNode.textContent.replace(/\\s+/g,' ').trim();if(s&&!/SCRIPT|STYLE/.test(w.currentNode.parentElement.tagName))t.push('TEXT '+s);}return JSON.stringify(i.concat(t,Array.from(p.querySelectorAll('[class*=stepper-step]')).map(function(e){return 'STEP '+e.className+' '+e.innerText;}),Array.from(p.querySelectorAll('img')).map(function(e){return 'IMG '+(e.src||'').length;})));})()", omic)))
manifest <- h$read_e2e_manifest()
ctx <- function(d, label, root) { x <- new.env(); x$driver <- d; x$label <- label; x$project_root <- root; dir.create(root, recursive = TRUE, showWarnings = FALSE); x$project_root <- normalizePath(root); x$dir <- out; x$notes <- list(); x }
go <- function(x, stages, names) { for (n in names) { t0 <- Sys.time(); e <- tryCatch({ stages[[n]](x); NULL }, error = function(e) conditionMessage(e)); say("  stage ", n, ": ", if (is.null(e)) "ok" else paste("FAILED", e), sprintf(" (%.0f s)", as.numeric(difftime(Sys.time(), t0, units = "secs")))); if (!is.null(e)) { png(x$driver, paste0("failed-", basename(x$project_root), "-", n)); say("    notes: ", js(x$driver, notes)); return(FALSE) } }; TRUE }
base <- function(x) h$e2e_project_base_dir(x$project_root, x$label)
told <- function(name, a, b) { m <- audDiff(a, b); say(name, ": gone ", length(m$gone), " new ", length(m$new), " changed ", length(m$changed), " | ", substr(paste(c(m$gone, m$new, m$changed), collapse = " ; "), 1, 700)) }
same <- function(name, a, b) { m <- audDiff(a, b, "sig"); r <- a$file[a$sig == "raw-only"]; say(name, ": files ", nrow(a), "/", nrow(b), "; read as content ", sum(a$sig != "raw-only"), "; differing: ", paste(m$changed, collapse = " ; "), "; only one side: ", paste(utils::head(c(m$gone, m$new), 30), collapse = " ; ")); utils::write.table(merge(a, b, by = "file", all = TRUE), file.path(out, paste0(gsub("[^a-z0-9]+", "-", tolower(name)), ".tsv")), sep = "\t", row.names = FALSE, quote = FALSE) }
work <- tempfile("projects-"); dir.create(work); label <- "same"
metab <- uxFeatureStages(manifest[["metab_lc"]]); lipid <- uxFeatureStages(manifest[["lipid_canonical"]]); all <- c("setup", "import", "design", "qc", "norm", "da", "summary")

run <- function(name, f) { say("==== ", name); tryCatch(f(), error = function(e) say("CASE ERROR ", conditionMessage(e))) }
if ("recheck" %in% only) {
  preview <- function(d) say("  preview '", js(d, "document.getElementById('project_path_preview').innerText"), "' | new-folder help visible ", js(d, "document.getElementById('new_folder_help').getClientRects().length>0"), " | note '", js(d, "document.getElementById('earlier_project_note').innerText"), "' | label '", js(d, "document.getElementById('experiment_label').value"), "' | folder ", js(d, "document.getElementById('project_dir').value"))
  open_setup <- function(d) { js(d, "(document.getElementById('start_analysis').click(),true)"); wait(d, "!!document.getElementById('experiment_label')"); Sys.sleep(1.5) }
  earlier <- function(d, folder) { h$e2e_set_input(d, "browse_earlier_typed", folder, timeout = 60000L); Sys.sleep(2.5); preview(d) }
  run("setup window", function() {
    d <- new_driver("recheck-setup"); root <- file.path(work, "w"); mk <- function(...) { p <- file.path(root, ...); dir.create(p, recursive = TRUE); p }
    mk("dataonly", "data"); mk("half", "results"); mk("old", "scripts", "lipidomics"); mk("integ", "scripts", "integration"); mk("two", "results"); mk("two", "scripts")
    h$e2e_select_omics(d, "lipidomics", timeout = 60000L); open_setup(d); preview(d)
    h$e2e_set_input(d, "project_dir", root, timeout = 60000L)
    for (l in c("fresh", "a:b", "old", "dataonly", "fresh")) { h$e2e_set_input(d, "experiment_label", l, timeout = 60000L); Sys.sleep(1.5); say(" label ", l); preview(d) }
    for (f in c("dataonly", "half", "old", "integ", "two")) { say(" earlier ", f); earlier(d, file.path(root, f)) }
    png(d, "recheck-earlier"); js(d, "(document.querySelector('#shiny-modal [data-dismiss=modal]').click(),true)"); Sys.sleep(1.5)
    open_setup(d); h$e2e_set_input(d, "project_dir", "/proc", timeout = 60000L); h$e2e_set_input(d, "experiment_label", "one", timeout = 60000L); Sys.sleep(1); js(d, "(document.getElementById('confirm_setup').click(),true)"); Sys.sleep(8)
    say("folder failure notice: ", js(d, notes)); open_setup(d); say("after starting again: '", js(d, notes), "' modal ", substr(js(d, modal), 1, 60)); try(d$stop()); if (!is.null(installed_process)) installed_process$kill_tree()
  })
  run("proteomics, session exported, summary, left, opened again", function() {
    prot <- uxProtStages(manifest[["prot_lfq"]]); d <- new_driver("recheck-prot"); a <- ctx(d, label, file.path(work, "p")); go(a, prot, c("setup", "import", "design", "qc", "norm"))
    pages <- function(when) say(when, ": DA status '", js(d, "(function(){var p=document.querySelector('[data-testid=prot-tab-da]');return p?p.innerText.replace(/\\s+/g,' ').slice(0,1500):'none';})()"), "'")
    leave <- function() { home(d); ask(d); say("question: ", js(d, modal)); png(d, "recheck-question"); js(d, "(document.querySelector('#shiny-modal [data-dismiss=modal]').click(),true)"); Sys.sleep(1.5)
      js(d, "(document.getElementById('use_earlier_project').click(),true)"); wait(d, "!!document.getElementById('start_other_project')", 90); Sys.sleep(1); say("question from the earlier-project button: ", js(d, modal)); png(d, "recheck-question-earlier"); other(d) }
    back <- function(when) { h$e2e_select_omics(d, "proteomics", timeout = 60000L); js(d, "(document.getElementById('use_earlier_project').click(),true)"); wait(d, "!!document.getElementById('browse_earlier_typed')"); Sys.sleep(1.5); earlier(d, base(a))
      js(d, "(document.getElementById('confirm_setup').click(),true)"); wait(d, "!!document.getElementById('reuse_project')"); Sys.sleep(1); js(d, "(document.getElementById('reuse_project').click(),true)"); h$e2e_wait_for_selector(d, "prot-tab-setup", timeout = 120000L); Sys.sleep(3)
      h$e2e_switch_workflow_tab(d, "proteomics", "differential_expression", timeout = 60000L); Sys.sleep(3); pages(paste(when, "before the load")); b <- audSig(base(a)); js(d, "(function(){var e=document.querySelector('[data-testid=prot-da-load-session]');var b=e.matches('button')?e:e.querySelector('button');b.click();return true;})()")
      Sys.sleep(45); say("notes ", js(d, notes)); pages(paste(when, "after the load, nothing run")); m <- audDiff(b, audSig(base(a))); say("files after the load: new ", length(m$new), " changed ", length(m$changed)); png(d, paste0("recheck-da-", gsub(" ", "-", when))) }
    leave(); back("exported only"); go(a, prot, c("da", "summary")); leave(); back("exported and summary"); try(d$stop()); if (!is.null(installed_process)) installed_process$kill_tree()
  })
  if (!"stop" %in% only) quit(save = "no")
}
if ("stop" %in% only) {
  logtext <- function(d) { js(d, "(function(){var w=document.getElementById('log-terminal-wrapper');if(!w.classList.contains('msr-open'))document.getElementById('log-terminal-header').click();return true;})()"); Sys.sleep(2.5); js(d, "document.getElementById('log_terminal_content').textContent") }
  run("a step that cannot end by itself is running", function() {
    d <- new_driver("stop"); a <- ctx(d, label, file.path(work, "a")); go(a, lipid, c("setup", "import", "design", "qc")); before <- audSig(base(a))
    h$e2e_switch_workflow_tab(d, "lipidomics", "norm", timeout = 60000L); id <- js(d, "(function(){var e=document.querySelector('[data-testid=lipid-norm-run]');var b=e.matches('button')?e:e.querySelector('button');return b.id;})()")
    js(d, sprintf("(document.getElementById('%s').click(),true)", id)); app <- look()$pid; kid <- NULL; t0 <- Sys.time()
    repeat { k <- ps::ps_children(ps::ps_handle(as.integer(app)), recursive = TRUE); if (length(k)) { kid <- k[[1L]]; ps::ps_suspend(kid); break }; if (difftime(Sys.time(), t0, units = "secs") > 60) break; Sys.sleep(0.05) }
    say("worker ", if (is.null(kid)) "none" else paste(ps::ps_pid(kid), ps::ps_status(kid))); Sys.sleep(3); say("still there after 3 s: ", ps::ps_is_running(kid), " notes ", js(d, notes))
    home(d); say("question: ", ask(d)); other(d); say("worker running after leaving: ", ps::ps_is_running(kid), "; children ", length(ps::ps_children(ps::ps_handle(as.integer(app)), recursive = TRUE)))
    m <- audDiff(before, audSig(base(a))); say("project A: gone ", length(m$gone), " changed ", paste(m$changed, collapse = " ; "), " new outside the hidden store: ", paste(grep("[.]dia-native", m$new, value = TRUE, invert = TRUE), collapse = " ; "), " | results accepted: ", sum(grepl("accepted-result", m$new)))
    say("technical log on the fresh page:\n", logtext(d))
    b <- ctx(d, "next", file.path(work, "b")); go(b, metab, c("setup", "import", "design", "qc", "norm")); home(d); ask(d); other(d); say("log on the fresh page after an idle project:\n", logtext(d))
    a$label <- label; h$e2e_select_omics(d, "lipidomics", timeout = 60000L); h$e2e_complete_project_setup(d, label, a$project_root, timeout = 60000L); wait(d, "!!document.getElementById('reuse_project')"); Sys.sleep(1); js(d, "(document.getElementById('reuse_project').click(),true)"); h$e2e_wait_for_selector(d, "lipid-tab-import", timeout = 120000L); Sys.sleep(3)
    say("reopened A: ", js(d, "document.getElementById('reopen_note_lipidomics').innerText")); go(a, lipid, c("import", "design", "qc", "norm", "da")); try(d$stop()); if (!is.null(installed_process)) installed_process$kill_tree()
  })
  quit(save = "no")
}
ref <- NULL
run("reference: metabolomics alone in a fresh app", function() { d <- new_driver("reference"); memory("empty app"); x <- ctx(d, label, file.path(work, "ref")); go(x, metab, "setup"); Sys.sleep(3); snap0 <<- snap(d, "metabolomics"); go(x, metab, all[-1]); ref <<- audSig(base(x)); memory("after metabolomics"); try(d$stop()); if (!is.null(installed_process)) installed_process$kill_tree() })
run("chain", function() {
  d <- new_driver("chain"); memory("empty app")
  a <- ctx(d, label, file.path(work, "a")); go(a, lipid, all); A <- audSig(base(a)); memory("A lipidomics finished")
  home(d); say("question opens: ", ask(d), " | ", js(d, modal)); png(d, "question")
  js(d, "(document.querySelector('#shiny-modal [data-dismiss=modal]').click(),true)"); Sys.sleep(1.5); say("after Go on: modal '", js(d, modal), "' connected ", js(d, "Shiny.shinyapp.isConnected()"), " pages ", js(d, "document.querySelectorAll('#dynamic_tabs .tab-pane[id^=shiny-tab-]').length")); told("A after Go on", A, audSig(base(a)))
  js(d, "(function(){var b=document.getElementById('start_analysis');b.click();b.click();return true;})()"); wait(d, "!!document.getElementById('start_other_project')"); Sys.sleep(1.5); say("Start Analysis pressed twice: windows ", js(d, "document.querySelectorAll('.modal').length"), " backdrops ", js(d, "document.querySelectorAll('.modal-backdrop').length"))
  other(d); memory("fresh page after A"); told("A after leaving", A, audSig(base(a))); A2 <- audSig(base(a))
  # B: the same label, another folder, another omic; interrupted while its differential analysis runs
  b <- ctx(d, label, file.path(work, "b")); go(b, metab, "setup"); Sys.sleep(3); s <- snap(d, "metabolomics"); say("B page against a fresh app: only here: ", paste(utils::head(setdiff(s, snap0), 20), collapse = " ; "), " | only fresh: ", paste(utils::head(setdiff(snap0, s), 20), collapse = " ; "))
  go(b, metab, all[2:7]); B <- audSig(base(b)); same("B against the reference", ref, B); told("A after B", A2, audSig(base(a))); memory("B metabolomics finished")
  # a running step
  h$e2e_switch_workflow_tab(d, "metabolomics", "norm", timeout = 60000L); id <- js(d, "(function(){var e=document.querySelector('[data-testid=metab-norm-run]');var b=e.matches('button')?e:e.querySelector('button');b.scrollIntoView();return b.id;})()")
  k0 <- look()$kids; say("before the step: children ", paste(k0, collapse = " ; ")); js(d, sprintf("(document.getElementById('%s').click(),true)", id))
  if (kind == "installed") { t0 <- Sys.time(); repeat { k <- look()$kids; if (length(setdiff(k, k0)) || difftime(Sys.time(), t0, units = "secs") > 60) break; Sys.sleep(0.2) }; say("step's process: ", paste(setdiff(k, k0), collapse = " ; ")) }
  home(d); say("question while a step runs: ", ask(d), " | notes: ", js(d, notes)); png(d, "question-running"); k <- look()$kids; say("children at the press: ", paste(k, collapse = " ; ")); B1 <- audSig(base(b)); other(d)
  Sys.sleep(3); say("children after leaving: ", paste(look()$kids, collapse = " ; ")); B2 <- audSig(base(b)); told("B from the press to the fresh page", B1, B2); told("B against its finished state", B, B2); memory("fresh page after a running step")
  # C: third project, the first one's label and data in a third folder: numbers as A
  c <- ctx(d, label, file.path(work, "c")); go(c, lipid, all); C <- audSig(base(c)); same("C against A", A, C); told("A after C", A2, audSig(base(a))); told("B after C", B2, audSig(base(b))); say("children: ", paste(look()$kids, collapse = " ; ")); memory("C lipidomics finished")
  # the same label in the same folder, then back to A and its session
  home(d); ask(d); other(d, FALSE); js(d, "(document.getElementById('use_earlier_project').click(),true)"); Sys.sleep(2); say("earlier project, nothing ticked: ", js(d, notes))
  h$e2e_select_omics(d, "lipidomics", timeout = 60000L); js(d, "(document.getElementById('use_earlier_project').click(),true)"); say("window: ", wait(d, "!!document.getElementById('browse_earlier_typed')"), " label '", js(d, "document.getElementById('experiment_label').value"), "'")
  Sys.sleep(1); h$e2e_set_input(d, "browse_earlier_typed", base(a), timeout = 60000L); Sys.sleep(2.5); png(d, "earlier"); say("note: ", js(d, "document.getElementById('earlier_project_note').innerText"), " | label ", js(d, "document.getElementById('experiment_label').value"), " | folder ", js(d, "document.getElementById('project_dir').value"), " | preview ", js(d, "document.getElementById('project_path_preview').innerText"))
  js(d, "(document.getElementById('confirm_setup').click(),true)"); say("reuse window: ", wait(d, "!!document.getElementById('reuse_project')")); Sys.sleep(1); js(d, "(document.getElementById('reuse_project').click(),true)"); h$e2e_wait_for_selector(d, "lipid-tab-import", timeout = 120000L); Sys.sleep(3); say("reopen note: ", js(d, "document.getElementById('reopen_note_lipidomics').innerText")); told("A after reopening", A2, audSig(base(a)))
  go(a, lipid, "da"); D <- audSig(base(a)); told("A after its session is loaded and analysed again", A2, D); same("A again against A", A, D); say("notes: ", js(d, notes)); memory("A reopened")
  # with A open again: start another and give the very same label and folder, as a new project
  home(d); ask(d); other(d); h$e2e_select_omics(d, "lipidomics", timeout = 60000L); h$e2e_complete_project_setup(d, label, a$project_root, timeout = 60000L); say("same label, same folder: ", wait(d, "!!document.getElementById('reuse_project')"), " | ", js(d, modal)); told("A at the question", D, audSig(base(a)))
  tryCatch(say("log errors: ", paste(utils::head(grep("ERROR|WARN|rror in", if (kind == "app") uxLogParts(d)$stderr else readLines(file.path(out, "chain-stderr.log"), warn = FALSE), value = TRUE), 30), collapse = "\n   ")), error = function(e) say("no log"))
  writeLines(if (kind == "app") uxLogParts(d)$stderr else "", file.path(out, "app-stderr.txt")); try(d$stop()); if (!is.null(installed_process)) installed_process$kill_tree()
})
