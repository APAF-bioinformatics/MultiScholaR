# Real key presses (Chrome DevTools Input events) on the pages of one route: tiles, workflow tabs, sub-tabs, windows,
# messages and the interactive volcano; then the proposed repairs tried in the page. Sourced by cases.R for case "keys".
key <- function(x, name, code = name, vk, modifiers = 0L, text = NULL) {
  session <- x$driver$get_chromote_session()
  args <- list(type = if (is.null(text)) "rawKeyDown" else "keyDown", key = name, code = code, windowsVirtualKeyCode = vk, nativeVirtualKeyCode = vk, modifiers = modifiers)
  if (!is.null(text)) args$text <- text
  do.call(session$Input$dispatchKeyEvent, args)
  session$Input$dispatchKeyEvent(type = "keyUp", key = name, code = code, windowsVirtualKeyCode = vk, nativeVirtualKeyCode = vk, modifiers = modifiers)
  Sys.sleep(0.12)
}
tabkey <- function(x, back = FALSE) key(x, "Tab", vk = 9L, modifiers = if (back) 8L else 0L)
enter <- function(x) key(x, "Enter", vk = 13L, text = "\r")
space <- function(x) key(x, " ", "Space", vk = 32L, text = " ")
escape <- function(x) key(x, "Escape", vk = 27L)
arrow <- function(x, side) key(x, paste0("Arrow", side), vk = switch(side, Left = 37L, Up = 38L, Right = 39L, Down = 40L))
at_js <- "(function(){var e=document.activeElement;if(!e||e===document.body){return 'body';}var n=e.tagName.toLowerCase()+(e.id?'#'+e.id:'')+' ['+((e.getAttribute('aria-label')||e.innerText||e.value||e.title||'').trim().replace(/\\s+/g,' ').slice(0,50))+']';if(e.tagName==='IFRAME'){try{var i=e.contentDocument.activeElement;n+=' -> '+(i?i.tagName.toLowerCase()+(i.id?'#'+i.id:'')+'.'+String(i.className&&i.className.baseVal!==undefined?i.className.baseVal:i.className).slice(0,40)+' ['+((i.innerText||i.placeholder||'').trim().slice(0,30))+']':'none');}catch(err){n+=' -> '+err.message;}}return n;})()"
at <- function(x) js(x, at_js)
top <- function(x) js(x, "(function(){if(document.activeElement){document.activeElement.blur();}window.scrollTo(0,0);var s=window.getSelection();if(s){s.removeAllRanges();}return true;})()")
walk <- function(x, presses, back = FALSE) { seen <- character(); for (i in seq_len(presses)) { tabkey(x, back); seen <- c(seen, at(x)); if (identical(seen[[length(seen)]], "body") && i > 3L) break }; seen }
active_tab <- function(x, tabset) js(x, sprintf("(function(){var t=document.getElementById(%s);var a=t&&t.querySelector('li.active > a');return a?a.getAttribute('data-value'):null;})()", q(tabset)))
focus_active <- function(x, tabset) js(x, sprintf("(function(){var a=document.getElementById(%s).querySelector('li.active > a');a.focus();return a.getAttribute('tabindex')+' role='+a.getAttribute('role')+' list='+a.closest('ul').getAttribute('role');})()", q(tabset)))
tab_order <- function(x, tabset) js(x, sprintf("Array.from(document.getElementById(%s).querySelectorAll(':scope > li > a')).map(function(a){return a.getAttribute('data-value')+':'+a.getAttribute('tabindex');}).join(' | ')", q(tabset)))
arrows <- function(x, tabset, label) {
  before <- focus_active(x, tabset)
  out <- list(attributes = before, order = tab_order(x, tabset), start = active_tab(x, tabset))
  for (side in c("Left", "Left", "Right", "Down")) { arrow(x, side); Sys.sleep(0.6); settle(x, 60, 900); out[[length(out) + 1L]] <- paste(side, "->", active_tab(x, tabset), "focus", at(x)) }
  note(label, out)
}
contrast <- function(x) {
  r <- tryCatch(uxAxe(x$driver), error = function(e) list(violations = list(), error = conditionMessage(e)))
  hit <- Filter(function(v) v$id %in% c("color-contrast", "aria-allowed-attr"), r$violations)
  list(counts = stats::setNames(lapply(hit, `[[`, "n"), vapply(hit, `[[`, "", "id")), examples = lapply(hit, function(v) vapply(v$nodes, function(n) paste(n$target, "::", sub("\n.*$", "", gsub("Fix any of the following:\n", "", n$summary))), "")), error = r$error)
}
repairs <- "(function(){var s=document.createElement('style');s.textContent='body.dark-mode .content-wrapper{color:#e4e4e4;} a:focus-visible, .btn:focus-visible, .form-control:focus-visible, .btn-file:focus-within{outline:2px solid #1f6fa8 !important;outline-offset:2px;} body.dark-mode a:focus-visible, body.dark-mode .btn:focus-visible, body.dark-mode .form-control:focus-visible, body.dark-mode .btn-file:focus-within{outline-color:#7fc4ff !important;} body.dark-mode .nav-pills > li > a{color:#e4e4e4 !important;} body.dark-mode .selectize-input input{color:#e4e4e4 !important;} .btn-primary,.btn-info{background-color:#1f6fa8 !important;color:#fff !important;} .btn-success{background-color:#1e7b45 !important;color:#fff !important;} .btn-danger{background-color:#b33a2b !important;color:#fff !important;} .btn-warning{background-color:#8a5a00 !important;color:#fff !important;}';document.head.appendChild(s);document.querySelectorAll('.nav-tabs, .nav-pills').forEach(function(u){u.setAttribute('role','tablist');Array.from(u.children).forEach(function(li){li.setAttribute('role','presentation');var a=li.querySelector(':scope > a');if(a){a.setAttribute('role','tab');}});});return document.querySelectorAll('ul[role=tablist]').length;})()"

keys_home <- function(x) {
  h$e2e_wait_for_selector(x$driver, "tile-proteomics", timeout = 60000L)
  settle(x, 60)
  top(x)
  note("HOME Tab walk", as.list(walk(x, 25L)))
  note("HOME tile focusable by script", js(x, "(function(){var e=document.getElementById('proteomics_box');e.focus();return document.activeElement===e;})()"))
  # Enter on Start Analysis with nothing chosen
  js(x, "(function(){var b=document.querySelector('[data-testid=\"btn-start-analysis\"]');b=b.matches('button')?b:b.querySelector('button');b.focus();return true;})()")
  js(x, listener); enter(x); settle(x, 30)
  note("HOME Enter on Start with no tile", js(x, "JSON.stringify(window.__ve.n.map(function(m){return m.text;}))"))
  note("NOTIFICATION markup", js(x, "(function(){var p=document.getElementById('shiny-notification-panel');var c=document.querySelector('.shiny-notification-close');return JSON.stringify({panel_role:p&&p.getAttribute('role'),panel_live:p&&p.getAttribute('aria-live'),close_tabindex:c&&c.tabIndex,close_role:c&&c.getAttribute('role'),in_live_region:!!(p&&p.closest('[aria-live]')),width:c&&c.getBoundingClientRect().width});})()"))
  # the setup window: focus, role, Escape
  js(x, "(function(){document.getElementById('proteomics_box').click();var b=document.querySelector('[data-testid=\"btn-start-analysis\"]');b=b.matches('button')?b:b.querySelector('button');b.focus();return true;})()")
  settle(x, 20); enter(x); settle(x, 30); Sys.sleep(1)
  modal <- "(function(){var m=Array.from(document.querySelectorAll('.modal')).filter(function(e){return e.checkVisibility();})[0];if(!m){return 'no window';}return JSON.stringify({title:(m.querySelector('.modal-title')||{}).innerText,role:m.getAttribute('role'),modal:m.getAttribute('aria-modal'),labelledby:m.getAttribute('aria-labelledby'),focus_inside:m.contains(document.activeElement),keyboard:m.getAttribute('data-keyboard')});})()"
  note("SETUP window", js(x, modal)); escape(x); Sys.sleep(1)
  note("SETUP window after Escape", js(x, modal))
  note("SETUP window Tab walk", as.list(walk(x, 10L)))
  js(x, "(function(){var b=Array.from(document.querySelectorAll('.modal button')).filter(function(e){return /Cancel/.test(e.innerText);})[0];if(b){b.focus();}return !!b;})()"); enter(x); settle(x, 20); Sys.sleep(1)
  note("SETUP window after Enter on Cancel", js(x, modal)); note("focus after Cancel", at(x))
  js(x, "(function(){if(document.getElementById('proteomics_box').classList.contains('selected')){document.getElementById('proteomics_box').click();}return true;})()")
  settle(x, 20)
}
keys_run <- function(x) {
  main <- "proteomics_workflow-workflow_tabs"
  step("home keys", keys_home(x))
  for (name in c("setup", "import", "design")) { uxProgress("stage %s", name); stages[[name]](x) }
  step("qc", stages$qc(x))
  step("undo window keys", {
    qc_tab(x, "protein", "Protein Replicate Filter")
    b <- id("qc", "protein_qc-replicate_filter-revert_protein_replicate_filter")
    js(x, sprintf("document.getElementById(%s).focus()", q(b))); note("focus on Undo", at(x)); enter(x); settle(x, 20); Sys.sleep(1)
    modal <- "(function(){var m=Array.from(document.querySelectorAll('.modal')).filter(function(e){return e.checkVisibility();})[0];if(!m){return 'no window';}return JSON.stringify({text:m.innerText.slice(0,200),role:m.getAttribute('role'),modal:m.getAttribute('aria-modal'),focus_inside:m.contains(document.activeElement)});})()"
    note("UNDO window by Enter", js(x, modal)); note("focus in window", at(x)); note("walk in window", as.list(walk(x, 6L))); escape(x); Sys.sleep(1); settle(x, 20)
    note("UNDO window after Escape", js(x, modal)); note("focus after the window", at(x))
  })
  step("norm", stages$norm(x)); step("da", stages$da(x))
  # every workflow tab opened once
  for (name in c("quality_control", "normalization", "differential_expression", "enrichment_analysis", "session_summary", "normalization")) go(x, name)
  step("tabs as shipped", {
    note("MAIN order after visiting all", tab_order(x, main))
    arrows(x, main, "MAIN arrow keys as shipped")
    go(x, "normalization"); sub <- id("norm", "norm_qc_tabs")
    for (name in c("RUV QC", "PCA", "RLE")) tab(x, sub, name)
    arrows(x, sub, "SUB arrow keys as shipped")
    top(x); note("NORMALIZATION Tab walk", as.list(walk(x, 45L)))
    go(x, "normalization"); focus_active(x, main); note("shift Tab from the open workflow tab", as.list(walk(x, 4L, back = TRUE)))
  })
  step("sidebar", note("SIDEBAR", js(x, "JSON.stringify(Array.from(document.querySelectorAll('.sidebar-menu a')).map(function(a){return {text:a.innerText.trim(),selected:a.getAttribute('aria-selected'),li:a.closest('li').className,bg:getComputedStyle(a).backgroundColor};}))")))
  step("volcano", {
    go(x, "differential_expression"); tab(x, id("da", "da_results_tabs"), "Volcano Plot"); settle(x, 60, 4000)
    note("VOLCANO frames", js(x, "JSON.stringify(Array.from(document.querySelectorAll('iframe')).filter(function(f){return f.checkVisibility();}).map(function(f){var d=null;try{d=f.contentDocument;}catch(e){}return {title:f.title,src:(f.src||'').slice(-60),tabbable:d?Array.from(d.querySelectorAll('a[href],button,input,select,textarea,[tabindex]')).filter(function(e){return e.tabIndex>=0&&e.checkVisibility();}).length:null,tabindex0:d?d.querySelectorAll('[tabindex=\"0\"]').length:null};}))"))
    top(x); seen <- walk(x, 400L)
    inside <- grep("^iframe", seen)
    note("VOLCANO walk", list(presses = length(seen), first_inside = if (length(inside)) inside[[1L]] else NA, last_inside = if (length(inside)) inside[[length(inside)]] else NA, presses_inside = length(inside), distinct_inside = length(unique(seen[inside])), first_stops = as.list(utils::head(seen[inside], 25L)), after = as.list(utils::tail(seen, 12L))))
    shot(x, "volcano", "the volcano after the key walk")
  })
  step("repairs tried in the page", {
    sys.source(file.path("tests", "ux-capture", "pages.R"), envir = globalenv())
    pages <- list(import = function() go(x, "setup_import"), qc = function() qc_tab(x, "protein", "Protein Intensity Filter"), norm = function() { go(x, "normalization"); tab(x, id("norm", "norm_qc_tabs"), "RUV QC") },
      table = function() { go(x, "differential_expression"); tab(x, id("da", "da_results_tabs"), "DA Results Table") }, volcano = function() tab(x, id("da", "da_results_tabs"), "Volcano Plot"), summary = function() go(x, "session_summary"))
    before <- lapply(pages, function(open) { open(); contrast(x) })
    note("REPAIRS before", before)
    note("REPAIRS lists given a role", js(x, repairs))
    after <- lapply(pages, function(open) { open(); contrast(x) })
    note("REPAIRS after", after)
    go(x, "normalization"); arrows(x, main, "MAIN arrow keys with the proposed roles")
    go(x, "normalization"); arrows(x, id("norm", "norm_qc_tabs"), "SUB arrow keys with the proposed roles")
    shot(x, "repaired", "the page with the proposed colours")
  })
}
