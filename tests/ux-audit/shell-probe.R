# audit-shell-1224: behaviour of the shell with the real module servers. Records what is seen; asserts nothing.
out <- "ux-out/shell-probe"; dir.create(out, recursive = TRUE, showWarnings = FALSE); out <- normalizePath(out)
which_cases <- commandArgs(trailingOnly = TRUE)
Sys.setenv(MULTISCHOLAR_E2E_ARTIFACT_DIR = file.path(out, "failure-artifacts"))
package <- normalizePath(".")
suppressMessages(pkgload::load_all(package, quiet = TRUE, export_all = TRUE, helpers = FALSE))
h <- new.env(parent = asNamespace("MultiScholaR"))
for (f in c("helper-e2e-manifest.R", "helper-e2e-browser.R", "helper-gui-entry.R")) sys.source(file.path("tests/testthat", f), envir = h)
sys.source("tests/ux-capture/capture.R", envir = globalenv())
say <- function(...) { line <- paste0(...); cat(line, "\n"); cat(line, "\n", file = file.path(out, "probe.txt"), append = TRUE) }
launch_with <- function(test_mode) {
  h$e2e_launch_spec <- function(launch_surface = "run_app") {
    launch <- function() { setwd(app_root); options(warn = 0, multischolar.test_mode = test_mode)
      pkgload::load_all(export_all = FALSE, helpers = FALSE, attach_testthat = FALSE); run_app(test_mode = test_mode) }
    environment(launch) <- list2env(list(app_root = package, test_mode = test_mode), parent = globalenv()); launch
  }
}
new_driver <- function(id, test_mode = TRUE) {
  launch_with(test_mode)
  d <- NULL
  for (i in 1:3) { d <- tryCatch(h$e2e_new_app_driver(id, launch_surface = "run_app", timeout = 90000L, load_timeout = 300000L, width = 1366L, height = 800L), error = function(e) { message(conditionMessage(e)); NULL }); if (!is.null(d)) break; Sys.sleep(15) }
  d
}
js <- function(d, code) tryCatch(d$get_js(code), error = function(e) paste("JSERR", conditionMessage(e)))
wait <- function(d, code, s = 60) { t0 <- Sys.time(); repeat { if (isTRUE(js(d, code))) return(TRUE); if (difftime(Sys.time(), t0, units = "secs") > s) return(FALSE); Sys.sleep(0.25) } }
key <- function(d, k, vk, text = NULL, repeats = 0L, code = k) {
  i <- d$get_chromote_session()$Input
  a <- list(type = if (is.null(text)) "rawKeyDown" else "keyDown", key = k, code = code, windowsVirtualKeyCode = vk); if (!is.null(text)) a$text <- text
  do.call(i$dispatchKeyEvent, a)
  for (n in seq_len(repeats)) do.call(i$dispatchKeyEvent, c(a, list(autoRepeat = TRUE)))
  i$dispatchKeyEvent(type = "keyUp", key = k, code = code, windowsVirtualKeyCode = vk); Sys.sleep(0.3)
}
enter <- function(d, r = 0L) key(d, "Enter", 13L, "\r", r); space <- function(d, r = 0L) key(d, " ", 32L, " ", r, "Space"); esc <- function(d) key(d, "Escape", 27L); down <- function(d) key(d, "ArrowDown", 40L); right <- function(d) key(d, "ArrowRight", 39L); tab <- function(d) key(d, "Tab", 9L)
type <- function(d, s) for (ch in strsplit(s, "")[[1]]) { d$get_chromote_session()$Input$dispatchKeyEvent(type = "keyDown", key = ch, text = ch); d$get_chromote_session()$Input$dispatchKeyEvent(type = "keyUp", key = ch); Sys.sleep(0.05) }
active <- "(function(){var e=document.activeElement;return e?e.tagName+'#'+e.id+'.'+e.className:'none';})()"
panes <- "Array.from(document.querySelectorAll('.tab-pane[id^=shiny-tab-]')).map(function(p){return p.id+(p.offsetParent!==null?'[shown]':'')+(p.parentElement.id?'@'+p.parentElement.id:'');}).join(' ')"
dupes <- "(function(){var c={};document.querySelectorAll('[id]').forEach(function(e){c[e.id]=(c[e.id]||0)+1;});return Object.keys(c).filter(function(k){return c[k]>1;}).slice(0,20).join(',');})()"
notes <- "Array.from(document.querySelectorAll('.shiny-notification')).map(function(n){return n.innerText.replace(/\\s+/g,' ').trim();}).join(' || ')"
menu <- function(d, v) { js(d, sprintf("(function(){var a=document.querySelector('.sidebar-menu a[data-value=\"%s\"]');if(!a)return false;a.click();return true;})()", v)); Sys.sleep(1.2) }
shot <- function(d, n) tryCatch({ st <- uxState(d); uxPng(d, file.path(out, paste0(n, ".png")), 1366L, st$page_height) }, error = function(e) NULL)
tick <- function(d, o) js(d, sprintf("(document.getElementById('%s_box').click(),true)", o))
setup <- function(d, omics, label, dir, how = NULL) {
  wait(d, "!!document.getElementById('msr-announce') && !!(window.Shiny&&Shiny.shinyapp&&Shiny.shinyapp.isConnected())", 90)
  for (o in omics) { tick(d, o); Sys.sleep(0.4) }
  js(d, "(document.getElementById('start_analysis').click(),true)"); wait(d, "!!document.getElementById('experiment_label')"); Sys.sleep(1)
  js(d, sprintf("(function(){var s=function(i,v){var e=document.getElementById(i);e.value=v;e.dispatchEvent(new Event('input',{bubbles:true}));e.dispatchEvent(new Event('change',{bubbles:true}));};s('experiment_label','%s');s('project_dir','%s');return true;})()", label, dir)); Sys.sleep(1)
  js(d, "(document.getElementById('confirm_setup').click(),true)")
  if (!is.null(how)) { wait(d, sprintf("!!document.getElementById('%s')", how)); Sys.sleep(0.8); js(d, sprintf("(document.getElementById('%s').click(),true)", how)) }
}
started <- function(d) { p <- uxLogParts(d); x <- c(p$stdout, p$stderr); table(sub(".*Calling server function for ", "", grep("Calling server function for", x, value = TRUE))) }
run <- function(name, fun) if (!length(which_cases) || name %in% which_cases) { say("\n===== ", name); d <- NULL
  tryCatch({ setTimeLimit(elapsed = 1200, transient = TRUE); fun() }, error = function(e) say("CASE ERROR: ", conditionMessage(e))); setTimeLimit() }
manifest <- h$read_e2e_manifest()
val <- function(d, omic, step) tryCatch(as.character(h$e2e_digest_step_status(h$e2e_state_digest(d), omic, step)), error = function(e) paste("?", conditionMessage(e)))

run("order", function() {
  orders <- list(c("lipidomics", "transcriptomics", "metabolomics", "proteomics"), c("integration", "proteomics", "lipidomics", "metabolomics", "transcriptomics"))
  for (ord in orders) { d <- new_driver(paste0("order-", ord[[1]])); root <- withr::local_tempdir()
    setup(d, ord[[1]], "one", root); say(ord[[1]], " page: ", wait(d, sprintf("!!document.querySelector('#shiny-tab-%s_tab h2')", ord[[1]]), 120)); Sys.sleep(3)
    for (o in ord[-1]) { menu(d, "home"); tick(d, o); wait(d, sprintf("!!document.getElementById('shiny-tab-%s_tab')", o), 60); Sys.sleep(3); say("added ", o, " | notes: ", js(d, notes)); say("  auto note shown: ", js(d, "Array.from(document.querySelectorAll('.integration-auto-note')).filter(function(e){return e.offsetParent!==null;}).map(function(e){return e.innerText;}).join()")) }
    menu(d, "home"); js(d, "(document.getElementById('start_analysis').click(),true)"); wait(d, "!!document.getElementById('start_other_project')"); Sys.sleep(1); say("question: ", js(d, "document.getElementById('shiny-modal').innerText.replace(/\\s+/g,' ')")); shot(d, paste0("question-", ord[[1]])); esc(d); Sys.sleep(1.5); say("after Escape: window ", js(d, "!!document.getElementById('shiny-modal')"), " focus ", js(d, active))
    say("panes: ", js(d, panes)); say("duplicate ids: ", js(d, dupes)); t <- started(d); say("server starts: ", paste(names(t), t, collapse = "; "))
    if (ord[[1]] == "lipidomics") { menu(d, "home"); shot(d, "home-auto-note-open-project"); tick(d, "integration"); Sys.sleep(2); say("clicked integration tile: ", js(d, notes)) }
    for (o in unique(c(ord, "integration"))) { menu(d, paste0(o, "_tab")); say("menu ", o, " -> ", js(d, "Array.from(document.querySelectorAll('.tab-pane[id^=shiny-tab-]')).filter(function(p){return p.offsetParent!==null;}).map(function(p){return p.id+':'+Array.from(p.querySelectorAll('h2')).filter(function(h){return h.offsetParent!==null;}).map(function(h){return h.innerText.trim();}).join('/');}).join(' + ')"), " | marked ", js(d, "Array.from(document.querySelectorAll('.sidebar-menu li.active')).map(function(l){return l.innerText.trim();}).join()")) }
    d$stop() }
})
run("keep_while_running", function() {
  d <- new_driver("keep"); root <- withr::local_tempdir(); lane <- manifest[["prot_dia"]]
  setup(d, "proteomics", "keep", root); wait(d, "!!document.getElementById('proteomics_workflow-setup_import-search_results')||!!document.querySelector('[data-testid=prot-import-process]')", 120)
  paths <- h$e2e_proteomics_project_paths(root, "keep"); h$guiEntryInstallUniprotCache(paths)
  h$e2e_upload_lane_inputs(d, lane); Sys.sleep(3)
  snap <- "JSON.stringify(Array.from(document.querySelectorAll('#shiny-tab-proteomics_tab input, #shiny-tab-proteomics_tab select')).filter(function(e){return e.id;}).map(function(e){return e.id+'='+(e.type==='checkbox'||e.type==='radio'?e.checked:(e.type==='file'?e.files.length:e.value));}))"
  before <- jsonlite::fromJSON(js(d, snap))
  js(d, "(function(){var b=document.querySelector('[data-testid=prot-import-process]');(b.matches('button')?b:b.querySelector('button')).click();return true;})()"); Sys.sleep(0.5)
  menu(d, "home"); tick(d, "metabolomics"); say("ticked metabolomics while import runs; status ", val(d, "proteomics", "setup_import"))
  say("metab page: ", wait(d, "!!document.getElementById('shiny-tab-metabolomics_tab')", 120))
  t0 <- Sys.time(); while (val(d, "proteomics", "setup_import") != "complete" && difftime(Sys.time(), t0, units = "secs") < 240) Sys.sleep(1)
  say("proteomics import status: ", val(d, "proteomics", "setup_import"), " | notes: ", js(d, notes))
  after <- jsonlite::fromJSON(js(d, snap)); say("inputs before ", length(before), " after ", length(after), " changed: ", paste(utils::head(setdiff(before, after), 10), collapse = " ; "))
  menu(d, "proteomics_tab"); js(d, "true"); h$e2e_complete_prot_design_from_manifest(d, lane, timeout = 240000L); say("design status: ", val(d, "proteomics", "design_matrix"))
  ml <- manifest[["metab_lc"]]; menu(d, "metabolomics_tab"); h$e2e_upload_lane_inputs(d, ml); h$e2e_click_process_import(d, "metabolomics"); Sys.sleep(8)
  say("metab import: ", val(d, "metabolomics", "setup_import")); say("notes: ", js(d, notes))
  # a third omic while the second has data and QC of the first is running
  menu(d, "proteomics_tab"); n0 <- js(d, "document.querySelectorAll('.shiny-notification').length")
  js(d, "(function(){var a=Array.from(document.querySelectorAll('#proteomics_workflow-workflow_tabs a[data-toggle=tab]'));return a.length;})()")
  menu(d, "home"); tick(d, "lipidomics"); Sys.sleep(4); say("after lipidomics: prot design ", val(d, "proteomics", "design_matrix"), " metab import ", val(d, "metabolomics", "setup_import"))
  say("panes: ", js(d, panes)); say("dupes: ", js(d, dupes)); t <- started(d); say("server starts: ", paste(names(t), t, collapse = "; ")); say("root dirs: ", paste(list.files(root), collapse = ","), " results: ", paste(list.files(file.path(root, "keep", "results")), collapse = ","))
  d$stop()
})
run("keys", function() {
  d <- new_driver("keys"); root <- withr::local_tempdir(); wait(d, "!!document.getElementById('msr-announce')", 90); Sys.sleep(2)
  js(d, "(window.__tog=0,window.__o=toggleOmicSelection,window.toggleOmicSelection=function(o){window.__tog++;return window.__o(o);},true)")
  js(d, "(document.getElementById('proteomics_box').focus(),true)"); enter(d); say("Enter once toggles: ", js(d, "window.__tog"), " selected ", js(d, "document.getElementById('proteomics_box').className"))
  js(d, "(window.__tog=0,true)"); space(d); say("Space once toggles: ", js(d, "window.__tog"), " scrollY ", js(d, "window.scrollY"))
  js(d, "(window.__tog=0,true)"); enter(d, 5L); say("Enter held (5 repeats) toggles: ", js(d, "window.__tog"), " class ", js(d, "document.getElementById('proteomics_box').className"))
  js(d, "(selectedOmics.includes('proteomics')||toggleOmicSelection('proteomics'),true)"); Sys.sleep(1)
  setup(d, character(), "keys", root); wait(d, "!!document.querySelector('#shiny-tab-proteomics_tab h2')", 120); Sys.sleep(5)
  say("focus after Continue: ", js(d, active))
  say("tab lists: ", js(d, "Array.from(document.querySelectorAll('#shiny-tab-proteomics_tab ul.nav')).map(function(u){return u.id+':'+u.getAttribute('role')+':'+u.querySelectorAll(':scope>li>a').length+':tabbable='+Array.from(u.querySelectorAll(':scope>li>a')).filter(function(a){return a.tabIndex>=0;}).length;}).join(' | ')"))
  # drop-downs
  menu(d, "metabolomics_tab"); menu(d, "home"); tick(d, "metabolomics"); Sys.sleep(4); menu(d, "metabolomics_tab")
  for (sel in c("#shiny-tab-proteomics_tab", "#shiny-tab-metabolomics_tab")) { menu(d, sub("#shiny-tab-", "", sel)); say(sel, " selectize ids: ", js(d, sprintf("Array.from(document.querySelectorAll('%s select.selectized')).filter(function(s){return s.nextElementSibling&&s.nextElementSibling.offsetParent!==null;}).map(function(s){return s.id+'('+Object.keys(s.selectize.options).length+')='+s.value;}).join(' ')", sel))) }
  menu(d, "metabolomics_tab"); js(d, "(function(){var a=document.querySelector('#metabolomics_workflow-workflow_tabs, #shiny-tab-metabolomics_tab ul.nav-pills').querySelector('a[data-value=norm]');if(a)a.click();return !!a;})()"); Sys.sleep(3)
  pick <- "(function(){var s=Array.from(document.querySelectorAll('#shiny-tab-metabolomics_tab select.selectized')).filter(function(s){return s.nextElementSibling.offsetParent!==null&&Object.keys(s.selectize.options).length>2;})[0];if(!s)return null;window.__s=s;s.selectize.focus();return s.id+'='+s.value;})()"
  say("focus drop-down: ", js(d, pick)); Sys.sleep(0.5); down(d); down(d); enter(d); say("after Down Down Enter: ", js(d, "window.__s.value"), " open ", js(d, "window.__s.selectize.isOpen"), " focus ", js(d, active))
  js(d, "(window.__s.selectize.open(),true)"); esc(d); say("Escape closes drop-down: open=", js(d, "window.__s.selectize.isOpen"))
  num <- "(function(){var e=Array.from(document.querySelectorAll('#shiny-tab-metabolomics_tab input[type=number]')).filter(function(x){return x.offsetParent!==null;})[0];if(!e)return null;window.__n=e;e.focus();return e.id+'='+e.value;})()"
  say("number box: ", js(d, num)); key(d, "ArrowUp", 38L); say("after Up: ", js(d, "window.__n.value"))
  # nested tab lists
  say("nested: ", js(d, "(function(){var u=Array.from(document.querySelectorAll('#shiny-tab-metabolomics_tab .tab-pane.active ul.nav')).filter(function(x){return x.offsetParent!==null;});if(!u.length)return 'none';var a=u[0].querySelector('li.active>a');a.focus();window.__u=u[0];return u.map(function(x){return x.id;}).join()+' at '+a.getAttribute('data-value');})()"))
  right(d); Sys.sleep(0.6); say("after Right: inner ", js(d, "window.__u.querySelector('li.active>a').getAttribute('data-value')"), " outer ", js(d, "document.querySelector('#shiny-tab-metabolomics_tab ul.nav-pills>li.active>a').getAttribute('data-value')"), " focus ", js(d, active))
  # existing-design window
  js(d, "(function(){var a=document.querySelector('#shiny-tab-metabolomics_tab ul.nav-pills a[data-value=design]');a.click();return true;})()"); Sys.sleep(2)
  js(d, "(function(){var b=document.getElementById('metabolomics_workflow-design-show_import_modal');b.focus();b.click();return true;})()"); wait(d, "!!document.querySelector('#shiny-modal.in')", 20); Sys.sleep(1)
  say("window: role ", js(d, "document.getElementById('shiny-modal').getAttribute('role')"), " focus ", js(d, active)); for (i in 1:12) tab(d); say("after 12 Tabs inside window: ", js(d, "document.getElementById('shiny-modal').contains(document.activeElement)"))
  esc(d); Sys.sleep(1.5); say("Escape: window left=", js(d, "!!document.getElementById('shiny-modal')"), " focus ", js(d, active))
  # message close, focus after
  menu(d, "home"); tick(d, "proteomics"); Sys.sleep(1.5); js(d, "(document.querySelector('.shiny-notification-close').focus(),true)"); enter(d); Sys.sleep(1); say("focus after closing message: ", js(d, active), " notes left ", js(d, notes))
  # log box
  js(d, "(document.getElementById('log-terminal-header').focus(),true)"); lg <- "document.getElementById('log-terminal-wrapper').className+' h='+document.getElementById('log-terminal-wrapper').offsetHeight+' content='+(document.getElementById('log-content-wrapper').offsetHeight)+' exp='+document.getElementById('log-terminal-header').getAttribute('aria-expanded')"
  enter(d); Sys.sleep(1.5); say("log open: ", js(d, lg)); shot(d, "log-open"); space(d); Sys.sleep(1.5); say("log Space: ", js(d, lg)); js(d, "(function(){var b=document.getElementById('log-terminal-header');b.click();b.click();return true;})()"); Sys.sleep(2.5); say("log double click: ", js(d, lg)); js(d, "(function(){var b=document.getElementById('log-terminal-header');b.click();b.click();b.click();return true;})()"); Sys.sleep(3); say("log triple click: ", js(d, lg))
  # cost of the page pass
  say("pass count idle 10 s: ", js(d, "(window.__q=0,window.__old=document.querySelectorAll.bind(document),document.querySelectorAll=function(s){if(String(s).indexOf('.omic-selection-box:not')===0)window.__q++;return window.__old(s);},true)")); Sys.sleep(10); say("  passes: ", js(d, "window.__q")); d$stop()
})
run("filewindow", function() {
  d <- new_driver("filewindow", test_mode = FALSE); wait(d, "!!document.getElementById('msr-announce')", 90); Sys.sleep(2); tick(d, "lipidomics"); Sys.sleep(1)
  js(d, "(document.getElementById('start_analysis').focus(),document.getElementById('start_analysis').click(),true)"); wait(d, "!!document.getElementById('experiment_label')"); Sys.sleep(1.5)
  js(d, "(function(){var e=document.getElementById('experiment_label');e.value='typed';e.dispatchEvent(new Event('change',{bubbles:true}));document.getElementById('browse_dir').focus();document.getElementById('browse_dir').click();return true;})()"); say("file window: ", wait(d, "!!document.querySelector('.sF-modalContainer.in')", 30)); Sys.sleep(3)
  say("title/root: ", js(d, "document.querySelector('.sF-modalContainer .sF-title').innerText+' | '+(document.querySelector('.sF-modalContainer .sF-breadcrumps')||{innerText:''}).innerText")); shot(d, "folder-window")
  say("focus: ", js(d, active)); esc(d); Sys.sleep(1.5)
  say("after Escape: folder window=", js(d, "!!document.querySelector('.sF-modalContainer')"), " setup window=", js(d, "!!document.getElementById('shiny-modal')"), " label=", js(d, "(document.getElementById('experiment_label')||{value:'gone'}).value"), " focus ", js(d, active)); shot(d, "folder-window-after-escape")
  d$stop()
})
run("values", function() {
  d <- new_driver("values"); root <- withr::local_tempdir(); lane <- manifest[["prot_dia"]]
  setup(d, "proteomics", "values", root); wait(d, "!!document.querySelector('[data-testid=prot-import-process]')", 120)
  paths <- h$e2e_proteomics_project_paths(root, "values"); h$guiEntryInstallUniprotCache(paths)
  f <- "JSON.stringify([(document.getElementById('proteomics_workflow-design_matrix-builder-formula_string')||{}).value,document.getElementById('proteomics_workflow-setup_import-capitalize_fasta')&&document.getElementById('proteomics_workflow-setup_import-capitalize_fasta').checked])"
  say("formula at start: ", js(d, f)); Sys.sleep(10); say("formula idle 10 s: ", js(d, f))
  h$e2e_upload_lane_inputs(d, lane); Sys.sleep(3); say("after upload: ", js(d, f)); h$e2e_click_process_import(d, "proteomics"); t0 <- Sys.time()
  while (val(d, "proteomics", "setup_import") != "complete" && difftime(Sys.time(), t0, units = "secs") < 240) Sys.sleep(1); Sys.sleep(5); say("after import, nothing added: ", js(d, f))
  js(d, "(function(){var e=document.getElementById('proteomics_workflow-design_matrix-builder-formula_string');e.value='~ 0 + group + batch';e.dispatchEvent(new Event('change',{bubbles:true}));return true;})()"); Sys.sleep(3); say("typed: ", js(d, f))
  menu(d, "home"); tick(d, "lipidomics"); wait(d, "!!document.getElementById('shiny-tab-lipidomics_tab')", 120); Sys.sleep(6); say("after adding lipidomics: ", js(d, f)); d$stop()
})
run("folders", function() {
  d <- new_driver("folders"); root <- withr::local_tempdir(); locked <- file.path(root, "locked"); locked <- "/proc"
  setup(d, "transcriptomics", "one", locked); Sys.sleep(4); say("locked folder: ", js(d, notes), " | setup open ", js(d, "!!document.getElementById('experiment_label')")); shot(d, "locked")
  js(d, "(document.getElementById('start_analysis').click(),true)"); wait(d, "!!document.getElementById('experiment_label')"); Sys.sleep(2); say("Start again; box ", js(d, "document.getElementById('project_dir').value"), " notes ", js(d, notes))
  js(d, sprintf("(function(){var e=document.getElementById('experiment_label');e.value='two';e.dispatchEvent(new Event('change',{bubbles:true}));e=document.getElementById('project_dir');e.value='%s';e.dispatchEvent(new Event('change',{bubbles:true}));return true;})()", root)); Sys.sleep(1); say("preview: ", js(d, "document.getElementById('project_path_preview').innerText"), " notes ", js(d, notes))
  js(d, "(document.getElementById('confirm_setup').click(),true)"); say("page: ", wait(d, "!!document.querySelector('#shiny-tab-transcriptomics_tab h2')", 120)); Sys.sleep(3); say("dirs ", paste(list.files(root), collapse = ",")); d$stop()
  # reopen; add an omic the project never had
  d <- new_driver("reopen"); kd <- file.path(root, "two", "results", "transcriptomics"); dir.create(kd, recursive = TRUE, showWarnings = FALSE); writeLines("mine", file.path(kd, "keep.tsv")); before <- tools::md5sum(list.files(file.path(root, "two"), recursive = TRUE, full.names = TRUE))
  wait(d, "!!document.getElementById('msr-announce')", 90); tick(d, "transcriptomics"); Sys.sleep(1); js(d, "(document.getElementById('start_analysis').click(),true)"); wait(d, "!!document.getElementById('experiment_label')"); Sys.sleep(1)
  js(d, sprintf("(function(){var s=function(i,v){var e=document.getElementById(i);e.value=v;e.dispatchEvent(new Event('change',{bubbles:true}));};s('experiment_label','two');s('project_dir','%s');return true;})()", root)); Sys.sleep(1); js(d, "(document.getElementById('confirm_setup').click(),true)"); wait(d, "!!document.getElementById('cancel_reuse')"); Sys.sleep(1); say("exists window: ", js(d, "document.getElementById('shiny-modal').innerText.replace(/\\s+/g,' ')"))
  esc(d); wait(d, "!!document.getElementById('experiment_label')"); Sys.sleep(1.5); say("Escape back to setup: ", js(d, "document.getElementById('experiment_label').value+' @ '+document.getElementById('project_dir').value"), " backdrops ", js(d, "document.querySelectorAll('.modal-backdrop').length"), " continue disabled ", js(d, "document.getElementById('confirm_setup').disabled"))
  js(d, "(document.getElementById('confirm_setup').click(),true)"); wait(d, "!!document.getElementById('reuse_project')"); Sys.sleep(1); js(d, "(document.getElementById('reuse_project').click(),true)"); say("reopened: ", wait(d, "!!document.querySelector('#shiny-tab-transcriptomics_tab h2')", 120)); Sys.sleep(3)
  say("note: ", js(d, "document.getElementById('reopen_note_transcriptomics').innerText")); after <- tools::md5sum(names(before)); say("files unchanged: ", identical(before, after))
  menu(d, "home"); tick(d, "lipidomics"); Sys.sleep(5); menu(d, "lipidomics_tab"); say("note on never-used omic: ", js(d, "document.getElementById('reopen_note_lipidomics').innerText")); shot(d, "never-used-omic-note"); d$stop()
})
run("stripes", function() {
  d <- new_driver("stripes"); wait(d, "!!document.getElementById('msr-announce')", 90); d$get_js(paste(readLines("tests/ux-audit/contrast.js"), collapse = "\n"))
  stats <- data.frame(Assay = "LCMS_Pos", Original = 100L, Filtered = 80L, Removed = 20L, Percent_Retained = 80)
  html <- as.character(omicQcIntensityAssayTabsUi(stats, identity, c(intensity_original_label = "Original metabolites:")))
  js(d, sprintf("(function(){window.__audOff=true;var e=document.createElement('div');e.id='aud';e.innerHTML=%s;document.querySelector('#shiny-tab-home').prepend(e);return true;})()", jsonlite::toJSON(html, auto_unbox = TRUE))); Sys.sleep(1)
  scan <- function(what) for (dark in c("true", "false")) { js(d, sprintf("(document.body.classList.toggle('dark-mode',%s),true)", dark)); Sys.sleep(1); say(what, " dark=", dark, " under need: ", js(d, "JSON.stringify(window.__audC().filter(function(x){return x.el.indexOf('td')>=0||x.el.indexOf('th')>=0||x.el.indexOf('table')>=0;}))"), " cells ", js(d, "Array.from(document.querySelectorAll('#aud td')).slice(0,3).map(function(e){var r=getComputedStyle(e.parentElement);return getComputedStyle(e).color+' on '+r.backgroundColor;}).join(' ; ')")); shot(d, paste0(what, "-", dark)) }
  scan("intensity")
  # the RUV association table: the module's own wrapper with a table as renderTable(striped) draws it
  slots <- omicNormRuvKDiagnosticSlots(identity, modifyList(omicGuiConfig("metabolomics")$norm %||% list(), list()))
  wrap <- as.character(htmltools::tagList(slots)); say("wrapper found: ", grepl("color: #212529", wrap))
  tab <- "<table class='table shiny-table table-striped spacing-s' style='width:auto;'><thead><tr><th>Assay</th><th>Factor</th></tr></thead><tbody><tr><td>LCMS</td><td>1</td></tr><tr><td>GCMS</td><td>2</td></tr><tr><td>LCMS</td><td>3</td></tr></tbody></table>"
  js(d, sprintf("(function(){var e=document.getElementById('aud');e.innerHTML=%s;document.getElementById('dark_mode_toggle');return true;})()", jsonlite::toJSON(paste0("<div style=\"color: #212529;\"><div class='shiny-html-output'>", tab, "</div></div>"), auto_unbox = TRUE))); scan("ruv")
  say(js(d, "JSON.stringify(window.__audC().filter(function(x){return x.el.indexOf('td')>=0||x.el.indexOf('table')>=0;}))")); shot(d, "intensity-table-dark"); d$stop()
})
run("untick", function() {
  d <- new_driver("untick"); root <- withr::local_tempdir(); setup(d, "lipidomics", "untick", root); wait(d, "!!document.querySelector('#shiny-tab-lipidomics_tab h2')", 120); Sys.sleep(3)
  menu(d, "home"); tick(d, "lipidomics"); Sys.sleep(3); say("only omic unticked: notes ", js(d, notes), " | selected ", js(d, "Array.from(document.querySelectorAll('.omic-selection-box.selected')).map(function(e){return e.id;}).join()"), " | menu ", js(d, "document.querySelector('.sidebar-menu').innerText.replace(/\\s+/g,' ')"), " | home ", js(d, "document.getElementById('home_project').innerText"))
  tick(d, "metabolomics"); Sys.sleep(6); say("metabolomics added while lipidomics is unticked: ", js(d, notes), " | menu ", js(d, "document.querySelector('.sidebar-menu').innerText.replace(/\\s+/g,' ')"))
  tick(d, "lipidomics"); Sys.sleep(6); menu(d, "lipidomics_tab"); say("lipidomics back: panes ", js(d, panes), " | dupes ", js(d, dupes)); t <- started(d); say("server starts: ", paste(names(t), t, collapse = "; "))
  lane <- manifest[["lipid_canonical"]]; h$e2e_upload_lane_inputs(d, lane); Sys.sleep(3); h$e2e_click_process_import(d, "lipidomics"); menu(d, "home"); tick(d, "lipidomics"); Sys.sleep(1); say("unticked right after pressing Import: selected ", js(d, "Array.from(document.querySelectorAll('.omic-selection-box.selected')).map(function(e){return e.id;}).join()"), " notes ", js(d, notes)); Sys.sleep(8)
  say("later: import ", val(d, "lipidomics", "setup_import"), " selected ", js(d, "Array.from(document.querySelectorAll('.omic-selection-box.selected')).map(function(e){return e.id;}).join()"), " menu ", js(d, "document.querySelector('.sidebar-menu').innerText.replace(/\\s+/g,' ')"))
  if (!isTRUE(js(d, "document.getElementById('lipidomics_box').classList.contains('selected')"))) { tick(d, "lipidomics"); Sys.sleep(4) }
  menu(d, "lipidomics_tab"); r <- tryCatch({ h$e2e_complete_lipid_design_from_manifest(d, lane, timeout = 180000L); h$e2e_run_lipid_qc_finalize(d, timeout = 120000L); Sys.sleep(5); "done" }, error = conditionMessage); say("lipidomics goes on: ", r, " qc ", val(d, "lipidomics", "quality_control")); say("files: ", paste(list.files(file.path(root, "untick", "scripts", "lipidomics")), collapse = ","))
  d$stop()
})
run("labels", function() {
  d <- new_driver("labels"); root <- withr::local_tempdir(); dir.create(file.path(root, "plain", "data"), recursive = TRUE); dir.create(file.path(root, "holder"))
  wait(d, "!!document.getElementById('msr-announce')", 90); tick(d, "lipidomics"); Sys.sleep(1); js(d, "(document.getElementById('start_analysis').click(),true)"); wait(d, "!!document.getElementById('experiment_label')"); Sys.sleep(1)
  put <- function(i, v) { js(d, sprintf("(function(){var e=document.getElementById('%s');e.value=%s;e.dispatchEvent(new Event('change',{bubbles:true}));return true;})()", i, jsonlite::toJSON(v, auto_unbox = TRUE))); Sys.sleep(1.2) }
  see <- function(w) say(w, ": label problem '", js(d, "document.getElementById('experiment_label_problem').innerText"), "' folder problem '", js(d, "document.getElementById('project_dir_problem').innerText"), "' preview '", js(d, "document.getElementById('project_path_preview').innerText"), "' continue disabled ", js(d, "document.getElementById('confirm_setup').disabled"), " notes '", js(d, notes), "'")
  put("project_dir", root); for (l in c("a/b", "a:b", ".hidden", "ends.")) { put("experiment_label", l); js(d, "(document.getElementById('confirm_setup').click(),true)"); Sys.sleep(1.5); see(l) }
  put("experiment_label", "ok"); see("corrected"); put("project_dir", file.path(root, "missing")); js(d, "(document.getElementById('confirm_setup').click(),true)"); Sys.sleep(1.5); see("missing folder"); shot(d, "folder-problem"); put("project_dir", root); see("folder corrected")
  put("experiment_label", "plain"); see("a folder with only 'data'"); put("experiment_label", "holder"); see("an empty existing folder"); put("browse_earlier_typed", file.path(root, "holder")); say("earlier, not a project: ", js(d, "document.getElementById('earlier_project_note').innerText")); put("browse_earlier_typed", file.path(root, "plain", "")); say("earlier, only 'data': ", js(d, "document.getElementById('earlier_project_note').innerText"), " label ", js(d, "document.getElementById('experiment_label').value")); shot(d, "earlier"); esc(d); d$stop()
})
run("log2", function() {
  d <- new_driver("log2"); wait(d, "!!document.getElementById('log-terminal-header')", 90); Sys.sleep(4)
  lg <- "document.getElementById('log-terminal-wrapper').className+' h='+document.getElementById('log-terminal-wrapper').offsetHeight+' content='+(document.getElementById('log-content-wrapper').offsetHeight)+' exp='+document.getElementById('log-terminal-header').getAttribute('aria-expanded')"
  at <- unlist(js(d, "(function(){var r=document.getElementById('log-terminal-header').getBoundingClientRect();return [r.left+r.width/2,r.top+12];})()")); i <- d$get_chromote_session()$Input
  press <- function(n = 1L) { i$dispatchMouseEvent(type = "mousePressed", x = at[[1]], y = at[[2]], button = "left", clickCount = n); i$dispatchMouseEvent(type = "mouseReleased", x = at[[1]], y = at[[2]], button = "left", clickCount = n) }
  say("start ", js(d, lg)); for (gap in c(0.06, 0.12, 0.25, 0.5)) { at <- unlist(js(d, "(function(){var r=document.getElementById('log-terminal-header').getBoundingClientRect();return [r.left+r.width/2,r.top+12];})()")); press(1L); Sys.sleep(gap); press(2L); Sys.sleep(3); say("mouse double click, gap ", gap, ": ", js(d, lg)); shot(d, paste0("log-double-", gap)) }
  d$stop()
})
say("done")
