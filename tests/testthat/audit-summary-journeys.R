# Audit only: states of the Summary page the page's own screenshots do not show. Synthetic data only.
out <- file.path(getwd(), "audit-out"); dir.create(out, showWarnings = FALSE)
Sys.setenv(NOT_CRAN = "true", MULTISCHOLAR_E2E_INSTALLED = "1", MULTISCHOLAR_E2E_RUV_PANEL = "1", TESTTHAT = "true")
library(testthat)
root_pkg <- getwd()
setwd("tests/testthat")
suppressMessages(library(MultiScholaR))
env <- new.env(parent = asNamespace("MultiScholaR"))
for (f in list.files(".", "^helper.*[.]R$")) tryCatch(sys.source(f, env), error = function(e) message("helper ", f, ": ", conditionMessage(e)))
say <- function(...) { l <- sprintf(...); cat(l, "\n", sep = "", file = file.path(out, "said.txt"), append = TRUE); message(l) }
assign("say", say, env); assign("out", out, env)
body_code <- quote({
fx <- function(...) normalizePath(file.path("..", "testdata", "e2e", ...))
open_app <- function(case, omic, w = 1366L, h = 768L) {
  root <- tempfile("auds-"); dir.create(root)
  d <- e2e_new_app_driver(case_id = case, launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L, width = w, height = h)
  e2e_wait_for_selector(d, paste0("tile-", omic), timeout = 60000L)
  e2e_select_omics(d, omic, timeout = 60000L)
  e2e_complete_project_setup(d, case, root, timeout = 60000L)
  e2e_wait_for_js(d, "document.querySelector('.omic-bar') !== null", timeout = 90000L)
  Sys.sleep(3); d
}
js <- function(d, code) d$get_js(code)
txt <- function(d, sel) gsub("[[:space:]]+", " ", paste(js(d, sprintf("[...document.querySelectorAll(\"%s\")].filter(e=>e.getClientRects().length).map(e=>e.innerText).join(' | ')", sel)), collapse = " "))
shot <- function(d, name, sel = NULL) {
  js(d, "window.scrollTo(0,0)")
  d$get_screenshot(file.path(out, paste0(name, ".png")), selector = "viewport")
  if (!is.null(sel)) { js(d, sprintf("(function(){var e=document.querySelector(\"%s\"); if(e) e.scrollIntoView({block:'center'})})()", sel)); Sys.sleep(1)
    d$get_screenshot(file.path(out, paste0(name, "-part.png")), selector = "viewport"); js(d, "window.scrollTo(0,0)") }
}
idle <- function(d, s = 3) { try(e2e_wait_for_idle(d, timeout = 180000L)); Sys.sleep(s); try(e2e_wait_for_idle(d, timeout = 180000L)) }
open_again <- function(case, omic, root, reuse) {
  d <- e2e_new_app_driver(case_id = paste0(case, if (reuse) "-b"), launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L, width = 1366L, height = 768L)
  e2e_wait_for_selector(d, paste0("tile-", omic), timeout = 60000L); e2e_select_omics(d, omic, timeout = 60000L)
  e2e_complete_project_setup(d, case, root, timeout = 60000L)
  if (reuse) { Sys.sleep(2); e2e_click_testid(d, "btn-reuse-project", timeout = 60000L) }
  e2e_wait_for_js(d, "document.querySelector('.omic-bar') !== null", timeout = 90000L); Sys.sleep(3); d
}
run <- function(name, code) tryCatch(force(code), error = function(e) say("!! %s stopped: %s", name, substr(conditionMessage(e), 1, 600)))
stopd <- function(d) try(e2e_stop_driver(d))
sid <- function(omic, x) e2e_input_id(omic, "summary", x)
watch <- function(d) js(d, "(function(){window.said=[];new MutationObserver(function(){document.querySelectorAll('.shiny-notification').forEach(function(e){var t=e.innerText.replace(/\\s+/g,' ');if(window.said.indexOf(t)<0)window.said.push(t)})}).observe(document.body,{childList:true,subtree:true,characterData:true});return 1})()")
said <- function(d) { t <- paste(unlist(js(d, "window.said")), collapse = " || "); js(d, "(function(){window.said=[];return 1})()"); t }
state <- function(d, omic, tag, pic = NULL) {
  on.exit(say("  template: [%s]", txt(d, sprintf("#%s", sid(omic, "template_status")))))
  js(d, "document.querySelectorAll('.shiny-notification .shiny-notification-close').forEach(e=>e.click())"); Sys.sleep(1)
  say("## %s", tag)
  say("  steps: %s", txt(d, "ul.omic-steps > li > a")); say("  next: %s", txt(d, ".omic-next")); say("  bar: %s", txt(d, ".tab-pane.active .omic-bar"))
  for (p in c("part_save", "part_copy", "copy_status", "part_report", "comparisons_note", "export_not_needed_why", "ruviii_status")) say("  %s: %s", p, txt(d, sprintf("#%s", sid(omic, p))))
  say("  buttons: %s", js(d, sprintf("[...document.querySelectorAll('.tab-pane.active button, .tab-pane.active a.btn')].filter(b=>b.getClientRects().length&&(b.id||'').indexOf('%s')==0).map(b=>b.id.split('-').pop()+(b.disabled?' OFF':'')+(getComputedStyle(b).backgroundColor=='rgb(31, 111, 168)'?' FILLED':'')).join(' ; ')", sid(omic, ""))))
  say("  said since last: %s", said(d))
  if (!is.null(pic)) { shot(d, pic); js(d, "document.body.classList.add('dark-mode')"); Sys.sleep(1); d$get_screenshot(file.path(out, paste0(pic, "-dark.png")), selector = "viewport"); js(d, "document.body.classList.remove('dark-mode')") }
}
summ <- function(d, omic) { e2e_switch_workflow_tab(d, omic, "summary", timeout = 120000L); idle(d) }
press <- function(d, omic, id, times = 1L) {
  off <- isTRUE(js(d, sprintf("document.getElementById('%s').disabled", sid(omic, id)))); if (off) say("  (%s is off, press does nothing)", id)
  js(d, sprintf("(function(){for(var i=0;i<%d;i++)document.getElementById('%s').click();return 1})()", times, sid(omic, id))); idle(d, 4)
}
md5 <- function(dir) { f <- list.files(dir, recursive = TRUE); stats::setNames(unname(tools::md5sum(file.path(dir, f))), f) }
changed <- function(a, b) { f <- union(names(a), names(b)); f[!vapply(f, function(x) identical(unname(a[x]), unname(b[x])), NA)] }
recdiff <- function(a, b) { r <- function(x) { y <- strsplit(x, "\n")[[1]]; y }; a <- r(a); b <- r(b); c(setdiff(a, b), "--->", setdiff(b, a)) }
slurp <- function(f) if (file.exists(f)) paste(readLines(f, warn = FALSE), collapse = "\n") else "absent"
key <- function(s, k, code, mod = 0L) { s$Input$dispatchKeyEvent(type = "rawKeyDown", key = k, code = k, windowsVirtualKeyCode = code, modifiers = mod); s$Input$dispatchKeyEvent(type = "keyUp", key = k, code = k, windowsVirtualKeyCode = code, modifiers = mod) }

LI <- "lipidomics"; lroot <- tempfile("auds-"); dir.create(lroot); lcase <- "audsum"
base <- e2e_project_base_dir(lroot, lcase); src <- file.path(base, "scripts", LI); sumdir <- file.path(base, "results_summary", LI)
rec <- function() slurp(file.path(src, "analysis_record.json")); par <- function() slurp(file.path(src, "study_parameters.txt"))
integ <- function() md5(file.path(base, "integration"))
lane <- read_e2e_manifest()[["lipid_canonical"]]
da <- function(d) { e2e_switch_workflow_tab(d, LI, "de", timeout = 120000L); e2e_click_da_run(d, LI, timeout = 240000L); idle(d, 12); idle(d, 5) }
run("lipid", {
  d <- open_again(lcase, LI, lroot, FALSE); watch(d)
  e2e_upload_lane_inputs(d, lane); e2e_click_process_import(d, LI); e2e_wait_for_step_status(d, LI, "setup_import", "complete", timeout = 120000L)
  e2e_complete_lipid_design_from_manifest(d, lane, timeout = 180000L); e2e_run_lipid_qc_finalize(d, timeout = 120000L)
  e2e_run_lipid_normalization_export(d, timeout = 240000L); e2e_wait_for_step_status(d, LI, "normalization", "complete", timeout = 240000L)
  run("L0", { summ(d, LI); state(d, LI, "L0 normalised, no differential", "l0-no-da"); press(d, LI, "save_workflow_args"); state(d, LI, "L0b saved without differential"); go <- function(b) { say("  window: %s", txt(d, ".modal-content")); js(d, sprintf("(function(){var b=document.getElementById('%s');if(b)b.click();return !!b})()", sid(LI, b))); idle(d, 5) }
    press(d, LI, "copy_to_publication"); d$get_screenshot(file.path(out, "l0-question.png"), selector = "viewport"); go("without_da_cancel"); state(d, LI, "L0c0 question cancelled"); press(d, LI, "copy_to_publication"); go("without_da_go"); state(d, LI, "L0c copied"); say("  contrasts file, no analysis: %s", slurp(file.path(sumdir, "Study_report", "contrasts_tbl.tab")))
    press(d, LI, "generate_report"); go("without_da_go"); state(d, LI, "L0d report without differential", "l0d")
    e2e_set_input_and_idle(d, sid(LI, "experiment_label"), "", timeout = 60000L); press(d, LI, "save_workflow_args"); state(d, LI, "L0e Save with an empty label", "l0e"); say("  under the label: [%s]", txt(d, sprintf("#%s", sid(LI, "experiment_label_missing")))); e2e_set_input_and_idle(d, sid(LI, "experiment_label"), lcase, timeout = 60000L); say("  description: [%s]", js(d, sprintf("document.getElementById('%s').value", sid(LI, "description")))) })
  e2e_run_lipid_da(d, timeout = 240000L); e2e_wait_for_step_status(d, LI, "differential_analysis", "complete", timeout = 240000L)
  summ(d, LI); state(d, LI, "L1 ready")
  run("L2", { press(d, LI, "save_workflow_args", 2L); r1 <- rec(); p1 <- par(); i1 <- integ(); state(d, LI, "L2 saved (double click)") })
  run("L3", { press(d, LI, "copy_to_publication", 2L); state(d, LI, "L3 copied (double click)"); c1 <- md5(sumdir)
    say("  files in the folder: %d; results_summary holds: %s", length(c1), paste(list.files(dirname(sumdir)), collapse = ", ")) })
  run("L4", { press(d, LI, "generate_report"); state(d, LI, "L4 report made") })
  run("L5", { press(d, LI, "copy_to_publication"); state(d, LI, "L5 copied again, analysis unchanged", "l5-copied-again") })
  run("L6", { press(d, LI, "generate_report"); state(d, LI, "L6 report again")
    js(d, "document.querySelectorAll('.tab-pane.active details').forEach(e=>e.open=false)"); js(d, "window.scrollTo(0,document.body.scrollHeight)"); Sys.sleep(1); d$get_screenshot(file.path(out, "l6-closed-markers.png"), selector = "viewport") })
  run("keyboard", {
    s <- d$get_chromote_session(); js(d, "(function(){window.scrollTo(0,0);document.querySelector('ul.omic-steps li.active a').focus();return 1})()"); walk <- character()
    for (i in 1:18) { key(s, "Tab", 9L); Sys.sleep(.2); walk <- c(walk, js(d, "(function(){var e=document.activeElement,c=getComputedStyle(e),r=e.getBoundingClientRect(),t=document.elementFromPoint(r.x+r.width/2,r.y+Math.min(r.height/2,12));return e.tagName+'#'+(e.id||'').split('-').pop()+' '+(e.innerText||e.value||'').trim().replace(/\\s+/g,' ').slice(0,30)+' ['+c.outlineStyle+' '+c.outlineWidth+' shadow:'+(c.boxShadow!='none')+' y'+Math.round(r.top)+(t&&!e.contains(t)&&!t.contains(e)?' COVERED':'')+']'})()")); if (i == 9) d$get_screenshot(file.path(out, "keyboard-tab9.png"), selector = "viewport") }
    say("  tab order: %s", paste(walk, collapse = " > "))
    js(d, "(function(){window.vd=[...document.querySelectorAll('.tab-pane.active details')].filter(e=>e.getClientRects().length)[0];window.vd.querySelector('summary').focus();return 1})()"); s$Input$dispatchKeyEvent(type = "keyDown", key = "Enter", code = "Enter", windowsVirtualKeyCode = 13L, text = "\r"); s$Input$dispatchKeyEvent(type = "keyUp", key = "Enter", code = "Enter", windowsVirtualKeyCode = 13L); Sys.sleep(1)
    say("  Enter opens a closed section: %s", js(d, "window.vd.querySelector('summary').innerText+' '+window.vd.open"))
    say("  names: %s", js(d, "[...document.querySelectorAll('.tab-pane.active button,.tab-pane.active input,.tab-pane.active textarea,.tab-pane.active a.btn')].filter(e=>e.getClientRects().length).map(e=>e.id.split('-').pop()+'='+((e.labels&&e.labels.length)?e.labels[0].innerText:(e.getAttribute('aria-label')||e.innerText)).trim()+(e.getAttribute('aria-describedby')?' desc':'')).join(' ; ')"))
    say("  headings: %s", js(d, "[...document.querySelectorAll('.content-wrapper h1,.content-wrapper h2,.content-wrapper h3,.content-wrapper h4')].filter(e=>e.getClientRects().length).map(e=>e.tagName+' '+e.innerText.trim()).join(' ; ')"))
  })
  run("contrast", {
    tab <- "(function(){var o=[];[...document.querySelectorAll('.content-wrapper *')].forEach(function(e){if(!e.getClientRects().length)return;if(![...e.childNodes].some(n=>n.nodeType==3&&n.textContent.trim()))return;var c=getComputedStyle(e);function p(s){return s.match(/[\\d.]+/g).map(Number)}function L(r){var a=r.slice(0,3).map(v=>{v/=255;return v<=.03928?v/12.92:Math.pow((v+.055)/1.055,2.4)});return .2126*a[0]+.7152*a[1]+.0722*a[2]}var b=e,bg=null;while(b){var q=p(getComputedStyle(b).backgroundColor);if(q.length<4||q[3]>.99){bg=q;break}b=b.parentElement}bg=bg||[255,255,255];var x=L(p(c.color)),y=L(bg);var r=(Math.max(x,y)+.05)/(Math.min(x,y)+.05);if(r<4.5)o.push(r.toFixed(2)+' '+c.color+' on '+bg+' <'+e.tagName+'> '+e.textContent.trim().slice(0,50))});return [...new Set(o)].join('\\n')})()"
    js(d, "document.querySelectorAll('.tab-pane.active details').forEach(e=>e.open=true)")
    for (th in c("light", "dark")) { js(d, sprintf("document.body.classList.toggle('dark-mode', %s)", tolower(th == "dark"))); Sys.sleep(1.5); say("  contrast below 4.5, %s: [%s]", th, js(d, tab)); js(d, "window.scrollTo(0,document.body.scrollHeight)"); d$get_screenshot(file.path(out, paste0("l6-open-", th, ".png")), selector = "viewport") }
    js(d, "document.body.classList.remove('dark-mode')"); js(d, "document.querySelectorAll('.tab-pane.active details').forEach(e=>e.open=false)")
    s <- d$get_chromote_session()
    for (z in list(c(1280, 720), c(1024, 768), c(683, 384))) { s$Emulation$setDeviceMetricsOverride(width = z[1], height = z[2], deviceScaleFactor = 1, mobile = FALSE); Sys.sleep(2)
      say("  at %dx%d: page width %s of %s; bar buttons %s", z[1], z[2], js(d, "document.documentElement.scrollWidth"), js(d, "window.innerWidth"), js(d, "(function(){window.scrollTo(0,0);return [...document.querySelectorAll('.tab-pane.active .omic-bar .btn')].filter(b=>b.getClientRects().length).map(b=>{var r=b.getBoundingClientRect();return b.id.split('-').pop()+' '+[r.top,r.bottom,r.left,r.right].map(Math.round).join(',')}).join(' ; ')})()"))
      shot(d, sprintf("l6-%dx%d", z[1], z[2]), sprintf("#%s", sid(LI, "part_copy"))) }
    s$Emulation$clearDeviceMetricsOverride()
  })
  run("L7", { da(d); summ(d, LI); state(d, LI, "L7 differential run again, same settings", "l7-same-rerun"); say("  record on disk unchanged: %s; integration files changed: %d", identical(rec(), r1), length(changed(i1, integ())))
    press(d, LI, "copy_to_publication"); state(d, LI, "L7b copied without a new Save"); c2 <- md5(sumdir); say("  copied files that differ from the first copy: %s", paste(changed(c1, c2), collapse = ", "))
    press(d, LI, "generate_report"); state(d, LI, "L7c report without a new Save")
    press(d, LI, "save_workflow_args"); state(d, LI, "L7d saved afterwards")
    say("  what a new Save changes in the record: %s", substr(paste(recdiff(r1, rec()), collapse = " / "), 1, 1500)); say("  ... in study_parameters: %s", substr(paste(recdiff(p1, par()), collapse = " / "), 1, 1000)); say("  ... in the integration files: %s", paste(changed(i1, integ()), collapse = ", ")) })
  run("L8", { r2 <- rec(); e2e_switch_workflow_tab(d, LI, "de", timeout = 120000L); lfc <- e2e_input_id(LI, "da", "da_q_val_thresh"); e2e_set_input_and_idle(d, lfc, 0.01, timeout = 60000L); da(d); summ(d, LI)
    state(d, LI, "L8 differential run with q 0.01", "l8-changed-limit"); press(d, LI, "copy_to_publication"); state(d, LI, "L8b Copy pressed without Save", "l8b-copy-refused"); press(d, LI, "generate_report"); state(d, LI, "L8c Report pressed then")
    press(d, LI, "save_workflow_args"); state(d, LI, "L8d saved"); say("  record changed by the Save: %s", !identical(r2, rec())); press(d, LI, "copy_to_publication"); press(d, LI, "generate_report"); state(d, LI, "L8e copied, reported")
    say("  threshold in the copied settings: %s", paste(grep("0[.]01|q.val|threshold", readLines(file.path(sumdir, "Study_report", "study_parameters.txt")), value = TRUE), collapse = " / ")) })
  run("L9", { mode <- file.info(dirname(sumdir))$mode; Sys.chmod(dirname(sumdir), "0500", use_umask = FALSE); press(d, LI, "copy_to_publication"); state(d, LI, "L9 copy into a locked folder", "l9-copy-failed"); Sys.chmod(dirname(sumdir), mode, use_umask = FALSE)
    press(d, LI, "copy_to_publication"); state(d, LI, "L9b copy again, unlocked"); press(d, LI, "generate_report") })
  run("L10", { mode <- file.info(src)$mode; Sys.chmod(src, "0500", use_umask = FALSE); press(d, LI, "generate_report"); state(d, LI, "L10 report fails, an earlier report of the same analysis stands", "l10-report-failed"); Sys.chmod(src, mode, use_umask = FALSE); press(d, LI, "generate_report"); state(d, LI, "L10b report again") })
  run("L11", { daout <- list.files(file.path(base, "results", LI), "_long_annot[.]xlsx$", recursive = TRUE, full.names = TRUE)[[1L]]; old <- file.path(dirname(daout), sub("(KO|WT).*_long", "OLD-groupNEW_long", basename(daout))); file.copy(daout, old); say("  planted %s", basename(old))
    press(d, LI, "copy_to_publication"); say("  window: %s", txt(d, ".modal-content")); d$get_screenshot(file.path(out, "l11-window.png"), selector = "viewport")
    s <- d$get_chromote_session(); key(s, "Escape", 27L); idle(d); say("  window after Escape: %s", js(d, "!!document.querySelector('.modal-content')")); state(d, LI, "L11 older file, Escape", "l11-after-escape")
    press(d, LI, "generate_report"); state(d, LI, "L11b Report pressed"); js(d, sprintf("(function(){var b=document.getElementById('%s');if(b)b.click();return !!b})()", sid(LI, "set_aside_cancel"))); idle(d)
    press(d, LI, "copy_to_publication"); js(d, sprintf("document.getElementById('%s').click()", sid(LI, "set_aside_unmade"))); idle(d, 6); state(d, LI, "L11c moved and copied", "l11c-moved"); press(d, LI, "copy_to_publication"); state(d, LI, "L11d copied once more: is the moved note gone"); press(d, LI, "generate_report") })
  run("L11e", { sr <- file.path(sumdir, "Study_report"); say("  Study_report holds: %s", paste(list.files(sr), collapse = ", ")); f <- c(file.path(sr, "design_matrix.tab"), file.path(src, "design_matrix.tab")); f <- f[file.exists(f)]; bak <- paste0(tempfile(), seq_along(f)); file.copy(f, bak); unlink(f)
    press(d, LI, "generate_report"); state(d, LI, "L11e design table missing: incomplete report?", "l11e-incomplete"); say("  docx: %s", paste(list.files(sumdir, "docx$", recursive = TRUE), collapse = ", ")); file.copy(bak, f, overwrite = TRUE)
    press(d, LI, "generate_report"); state(d, LI, "L11f report again, table back"); press(d, LI, "copy_to_publication"); press(d, LI, "generate_report"); state(d, LI, "L11g copied and reported") })
  run("L12", { e2e_switch_workflow_tab(d, LI, "de", timeout = 120000L); js(d, sprintf("document.getElementById('%s').click()", e2e_input_id(LI, "da", "run_da_analysis"))); js(d, "[...document.querySelectorAll('ul.omic-steps > li > a')].pop().click()")
    for (i in 1:8) { Sys.sleep(.6); d$get_screenshot(file.path(out, sprintf("l12-running%d.png", i)), selector = "viewport"); say("  running %d: next [%s] bar [%s]", i, txt(d, ".omic-next"), txt(d, ".tab-pane.active .omic-bar")) }
    js(d, sprintf("document.getElementById('%s').click()", sid(LI, "save_workflow_args"))); idle(d, 12); idle(d); state(d, LI, "L12 after the step ended") })
  run("L12z", { press(d, LI, "save_workflow_args"); press(d, LI, "copy_to_publication"); press(d, LI, "generate_report"); state(d, LI, "L12z finished before the comparisons change"); cz <<- md5(sumdir) })
  run("L13", { b <- function(x) e2e_input_id(LI, "design", paste0("builder-", x)); e2e_switch_workflow_tab(d, LI, "design", timeout = 120000L); idle(d); e2e_set_input_and_idle(d, b("main_tabs"), "Contrasts", timeout = 60000L)
    ch <- e2e_selectize_option_values(d, b("contrast_group1"), timeout = 60000L); say("  groups: %s", paste(ch, collapse = ",")); ch <- ch[nzchar(ch)]
    e2e_set_selectize_values(d, b("contrast_group1"), utils::tail(ch, 1), timeout = 60000L, multiple = FALSE); e2e_set_selectize_values(d, b("contrast_group2"), ch[[1L]], timeout = 60000L, multiple = FALSE); e2e_click_input_id(d, b("add_contrast"), timeout = 60000L)
    e2e_set_selectize_values(d, b("contrast_group1"), ch[[1L]], timeout = 60000L, multiple = FALSE); e2e_set_selectize_values(d, b("contrast_group2"), utils::tail(ch, 1), timeout = 60000L, multiple = FALSE); e2e_click_input_id(d, b("add_contrast"), timeout = 60000L)
    say("  comparisons: %s", txt(d, sprintf("#%s", b("defined_contrasts_display")))); e2e_click_input_id(d, b("save_results"), timeout = 60000L); idle(d, 6); say("  window: %s", txt(d, ".modal-content"))
    summ(d, LI); state(d, LI, "L13 a comparison added on Design, differential not run again", "l13-comparison-added"); say("  DESIGN saved list: %s", slurp(file.path(src, "contrast_strings.tab")))
    press(d, LI, "copy_to_publication"); state(d, LI, "L13x Copy pressed as the page allows", "l13x"); press(d, LI, "generate_report"); state(d, LI, "L13y report"); cy <- md5(sumdir); say("  differ from the earlier copy: %s", paste(changed(cz, cy), collapse = ", "))
    say("  copied contrasts_tbl.tab: %s", slurp(file.path(sumdir, "Study_report", "contrasts_tbl.tab"))); say("  comparisons in the copied files: %s", paste(system2("grep", c("-rnoE", shQuote("group(KO|WT)[-_a-z]*group(KO|WT)|(KO|WT)[_.-](vs|minus)[_.-](KO|WT)"), shQuote(sumdir), "--include=*.t*"), stdout = TRUE), collapse = " / ")); say("  copied settings on comparisons: %s", paste(grep("omparison|ontrast", readLines(file.path(sumdir, "Study_report", "study_parameters.txt")), value = TRUE), collapse = " / "))
    press(d, LI, "save_workflow_args"); state(d, LI, "L13z saved with the changed list, differential not rerun", "l13z"); say("  record on comparisons: %s", paste(grep("omparison|ontrast", strsplit(rec(), "\n")[[1]], value = TRUE)[1:20], collapse = " / ")); say("  parameters: %s", paste(grep("omparison|ontrast", strsplit(par(), "\n")[[1]], value = TRUE), collapse = " / ")); da(d); summ(d, LI); state(d, LI, "L13b differential run with the new comparisons", "l13b"); press(d, LI, "copy_to_publication"); state(d, LI, "L13c Copy without Save") 
    press(d, LI, "save_workflow_args"); press(d, LI, "copy_to_publication"); press(d, LI, "generate_report"); state(d, LI, "L13d all three again") })
  run("L14", { e2e_switch_workflow_tab(d, LI, "norm", timeout = 120000L); js(d, sprintf("document.getElementById('%s').click()", e2e_input_id(LI, "norm", "reset_normalization"))); idle(d, 6); say("  window: %s", txt(d, ".modal-content")); js(d, "(function(){var b=document.querySelector('.modal-footer .btn-warning,.modal-footer .btn-danger,.modal-footer .btn-primary');if(b)b.click();return !!b})()"); idle(d, 5)
    say("  integration files left: %s", paste(names(integ()), collapse = ", ")); summ(d, LI); state(d, LI, "L14 normalisation undone", "l14-undone") })
  stopd(d)
})
run("reopened", { d <- open_again(lcase, LI, lroot, TRUE); watch(d); summ(d, LI); state(d, LI, "L15 project opened again, nothing loaded", "l15-reopened")
  press(d, LI, "save_workflow_args"); state(d, LI, "L15b Save pressed", "l15b"); press(d, LI, "copy_to_publication"); state(d, LI, "L15c Copy pressed")
  e2e_switch_workflow_tab(d, LI, "de", timeout = 120000L); e2e_click_da_load_session(d, LI, timeout = 120000L); idle(d, 6); js(d, "document.querySelectorAll('[id$=confirm_load_session],[id$=confirm_replace_session]').forEach(b=>b.click())"); idle(d, 10)
  summ(d, LI); state(d, LI, "L16 session loaded", "l16-loaded"); da(d); summ(d, LI); state(d, LI, "L17 differential run on the loaded session", "l17"); press(d, LI, "save_workflow_args"); state(d, LI, "L17b saved"); stopd(d) })

run("rna", { TR <- "transcriptomics"; h <- new.env(parent = environment()); for (e in parse("test-e2e-trx-journey.R")) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, h)
  ref <- trxDeclReference("trx_edge_12"); design <- utils::read.delim(file.path(ref$dir, "design_matrix.tab"), stringsAsFactors = FALSE); t <- 300000L; root <- tempfile("auds-"); dir.create(root); b <- e2e_project_base_dir(root, "audrna"); ifiles <- function() paste(list.files(file.path(b, "integration"), recursive = TRUE), collapse = ", ")
  d <- open_again("audrna", TR, root, FALSE); watch(d); h$.e2e_trx_import(d, file.path(ref$dir, "counts.tsv"), t); e2e_wait_for_step_status(d, TR, "setup_import", "complete", timeout = t); h$.e2e_trx_design(d, design, t); e2e_wait_for_step_status(d, TR, "design_matrix", "complete", timeout = t); h$.e2e_trx_qc(d, t); e2e_wait_for_step_status(d, TR, "quality_control", "complete", timeout = t)
  norm <- function(design) { e2e_switch_workflow_tab(d, TR, "norm", timeout = t); idle(d); js(d, "document.querySelectorAll('.tab-pane.active details').forEach(e=>e.open=true)"); e2e_set_input_and_idle(d, e2e_input_id(TR, "norm", "ruv_design"), design, timeout = 60000L); e2e_click_testid(d, "trx-norm-run", timeout = t); idle(d, 8); e2e_wait_for_step_status(d, TR, "normalization", "complete", timeout = t); idle(d, 5)
    e2e_switch_workflow_tab(d, TR, "de", timeout = t); e2e_click_testid(d, "trx-da-run", timeout = t); idle(d, 8); e2e_wait_for_step_status(d, TR, "differential_analysis", "complete", timeout = t); idle(d, 5); summ(d, TR) }
  run("R1", { norm("none"); state(d, TR, "R1 RNA without correction", "r1-no-ruv"); press(d, TR, "save_workflow_args"); state(d, TR, "R1b saved", "r1b-no-ruv-saved"); say("  integration: %s", ifiles()); press(d, TR, "copy_to_publication"); press(d, TR, "generate_report"); state(d, TR, "R1c report") })
  run("R2", { norm("groups_all_features"); state(d, TR, "R2 RNA with correction, after a run without", "r2-ruv"); press(d, TR, "save_workflow_args"); state(d, TR, "R2b saved BEFORE the export", "r2b-saved-before-export"); say("  integration: %s", ifiles())
    e2e_click_testid(d, "trx-summary-ruviii-export", timeout = t); idle(d, 8); state(d, TR, "R2c exported after the Save", "r2c-exported-after-save"); say("  integration: %s", ifiles()); press(d, TR, "copy_to_publication"); press(d, TR, "generate_report"); state(d, TR, "R2d copied and reported as the page says", "r2d-finished"); say("  integration: %s", ifiles())
    press(d, TR, "save_workflow_args"); state(d, TR, "R2e saved again"); say("  integration: %s", ifiles()) })
  run("R3", { norm("none"); state(d, TR, "R3 back to no correction", "r3") })
  stopd(d) })
})
eval(body_code, env)
