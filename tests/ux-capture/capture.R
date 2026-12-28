# UX capture (test tooling only; sourced by tests/ux-capture/run-route.R, never by the test suite). Each capture is a
# full-page PNG of the app at 1440x900 and 1366x768 (dark, the app's default), a light-theme PNG the first time a page is
# seen, and one JSON of what the page shows (tab path, text, inputs, buttons with their position at both sizes,
# notifications, modals, alerts, empty/busy/error outputs, console errors). The capture only reads the DOM, resizes the
# window and, for the light PNG, toggles the body class the header's moon button toggles.

.ux <- new.env(parent = emptyenv())
.ux$active <- FALSE
.ux$busy <- FALSE

uxSizes <- list(c(1440L, 900L), c(1366L, 768L))

uxCaptureStart <- function(dir) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  .ux$dir <- normalizePath(dir)
  .ux$seq <- 0L
  .ux$index <- list()
  .ux$seen_pages <- character()
  .ux$seen_tabs <- character()
  .ux$tabs_found <- list()
  .ux$controls_found <- list()
  .ux$console_seen <- 0L
  .ux$last_hash <- ""
  .ux$active <- TRUE
  .ux$deadline <- Inf
  .ux$skipped_for_time <- 0L
  invisible(TRUE)
}

uxStateJs <- r"---(
(function() {
  if (!window.__uxObs) {
    window.__uxNotes = window.__uxNotes || [];
    window.__uxObs = new MutationObserver(function(ms) {
      ms.forEach(function(m) {
        m.addedNodes.forEach(function(n) {
          if (n.nodeType !== 1) return;
          var nodes = (n.matches && n.matches('.shiny-notification')) ? [n] : Array.from(n.querySelectorAll ? n.querySelectorAll('.shiny-notification') : []);
          nodes.forEach(function(x) { window.__uxNotes.push({ text: (x.innerText || x.textContent || '').replace(/\s+/g, ' ').trim(), class: x.className }); });
        });
      });
    });
    window.__uxObs.observe(document.body, { childList: true, subtree: true });
  }
  function vis(el) {
    try { return el.checkVisibility ? el.checkVisibility({ checkVisibilityCSS: true }) : !!(el.offsetParent || el.getClientRects().length); }
    catch (e) { return false; }
  }
  function txt(el) { return el ? (el.innerText || el.textContent || '').replace(/\s+/g, ' ').trim() : ''; }
  function cssEsc(s) { return (window.CSS && CSS.escape) ? CSS.escape(s) : s; }
  function top(el) { return Math.round(el.getBoundingClientRect().top + window.scrollY); }
  var out = {};
  out.title = document.title;
  out.viewport = { width: window.innerWidth, height: window.innerHeight };
  out.dark_mode = document.body.classList.contains('dark-mode');
  out.page_height = Math.max(document.documentElement.scrollHeight, document.body.scrollHeight);
  out.page_width = Math.max(document.documentElement.scrollWidth, document.body.scrollWidth);
  out.app_busy = document.documentElement.classList.contains('shiny-busy');
  out.disconnected = !!document.getElementById('shiny-disconnected-overlay') ||
    !!(window.Shiny && Shiny.shinyapp && Shiny.shinyapp.isConnected && !Shiny.shinyapp.isConnected());
  var tabsets = [];
  document.querySelectorAll('ul.nav[data-tabsetid], ul.sidebar-menu, ul.nav.shiny-tab-input').forEach(function(ul) {
    if (!vis(ul) || tabsets.some(function(t) { return t.node === ul; })) return;
    var tabs = [];
    ul.querySelectorAll('a[data-toggle="tab"], a[data-bs-toggle="tab"]').forEach(function(a) {
      var li = a.closest('li');
      if (!vis(a)) return;
      tabs.push({ value: a.getAttribute('data-value') || txt(a), title: txt(a), active: !!(li && li.classList.contains('active')) || a.classList.contains('active'),
                  disabled: !!(li && li.classList.contains('disabled')) });
    });
    var id = ul.id || ul.getAttribute('data-tabsetid') || (ul.classList.contains('sidebar-menu') ? 'sidebar' : null);
    if (tabs.length) tabsets.push({ node: ul, id: id, tabs: tabs });
  });
  out.tabsets = tabsets.map(function(t) { return { id: t.id, tabs: t.tabs }; });
  var path = [];
  tabsets.forEach(function(t) {
    var a = t.tabs.filter(function(x) { return x.active; })[0];
    if (a) {
      var depth = 0, n = t.node; while (n) { depth++; n = n.parentElement; }
      path.push({ depth: depth, tabset: t.id, value: a.value, title: a.title });
    }
  });
  path.sort(function(a, b) { return a.depth - b.depth; });
  out.tab_path = path.map(function(p) { return { tabset: p.tabset, value: p.value, title: p.title }; });
  var main = document.querySelector('.content-wrapper') || document.body;
  out.main_text = txt(main).slice(0, 60000);
  out.sidebar_text = txt(document.querySelector('.main-sidebar'));
  function labelFor(el) {
    var l = '';
    if (el.id) { var lab = document.querySelector('label[for="' + cssEsc(el.id) + '"]'); if (lab) l = txt(lab); }
    if (!l) { var wrap = el.closest('label'); if (wrap) l = txt(wrap); }
    if (!l) { var box = el.closest('.shiny-input-container, .form-group'); if (box) { var cl = box.querySelector('label.control-label, label'); if (cl) l = txt(cl); } }
    if (!l) l = el.getAttribute('aria-label') || '';
    return l;
  }
  function helpFor(el) {
    var parts = [];
    var box = el.closest('.shiny-input-container, .form-group');
    if (box) box.querySelectorAll('.help-block, .form-text, .help-text, small.text-muted, .shiny-help-text').forEach(function(h) { var t = txt(h); if (t) parts.push(t); });
    if (box) [box.nextElementSibling, box.previousElementSibling].forEach(function(sib) {
      if (sib && sib.matches && sib.matches('.help-block, .form-text, .help-text, small.text-muted, span.help-block')) parts.push('[adjacent] ' + txt(sib));
    });
    var d = el.getAttribute('aria-describedby');
    if (d) d.split(/\s+/).forEach(function(i) { var h = document.getElementById(i); if (h) parts.push(txt(h)); });
    var ti = el.getAttribute('title') || el.getAttribute('data-original-title');
    if (ti) parts.push('[tooltip] ' + ti);
    if (el.getAttribute('placeholder')) parts.push('[placeholder] ' + el.getAttribute('placeholder'));
    return Array.from(new Set(parts)).join(' | ');
  }
  var inputs = [];
  document.querySelectorAll('input, select, textarea').forEach(function(el) {
    if (el.readOnly && el.closest('.input-group') && el.closest('.input-group').querySelector('input[type=file]')) return;
    if (el.type === 'hidden' || el.closest('.selectize-control') || el.closest('.irs') && !el.classList.contains('irs-hidden-input') && el.type !== 'text') return;
    var box = el.closest('.shiny-input-container, .form-group') || el;
    var probe = el;
    if (el.classList.contains('selectized')) probe = el.nextElementSibling || box;
    if (el.type === 'file' || el.classList.contains('irs-hidden-input') || el.type === 'checkbox' || el.type === 'radio') probe = box;
    if (!vis(probe)) return;
    var rec = { id: el.id || el.name || null, tag: el.tagName.toLowerCase(), type: el.type || null, label: labelFor(el), help: helpFor(el),
                enabled: !(el.disabled || box.classList.contains('shiny-input-disabled')), y: top(probe) };
    if (el.tagName === 'SELECT') {
      rec.value = Array.from(el.selectedOptions).map(function(o) { return o.value; });
      rec.value_text = Array.from(el.selectedOptions).map(function(o) { return txt(o); });
      rec.n_options = el.selectize ? Object.keys(el.selectize.options).length : el.options.length;
    } else if (el.type === 'checkbox' || el.type === 'radio') {
      rec.checked = el.checked; rec.value = el.value; rec.group = el.name || null;
    } else if (el.type === 'file') {
      rec.value = Array.from(el.files || []).map(function(f) { return f.name; });
    } else { rec.value = el.value; }
    inputs.push(rec);
  });
  out.inputs = inputs;
  var buttons = [], nodes = [];
  document.querySelectorAll('button, input[type=button], input[type=submit], a.btn, a.action-button, a.shiny-download-link, .action-button, a[href], .omic-selection-box, [onclick]').forEach(function(el) {
    if (!vis(el) || el.closest('.sidebar-menu, .nav-tabs, .nav-pills, .selectize-control, .dataTables_paginate') || el.getAttribute('data-toggle') === 'tab') return;
    if (el.matches('[onclick]') && el.closest('.dataTables_wrapper, .js-plotly-plot')) return;
    if (nodes.indexOf(el) >= 0) return;
    nodes.push(el);
    var kind = el.classList.contains('shiny-download-link') ? 'download'
      : (el.matches('a[href]') && !el.matches('.btn, .action-button') && !/^#?$/.test(el.getAttribute('href') || '')) ? 'link' : 'button';
    buttons.push({ id: el.id || null, label: (txt(el) || el.value || el.getAttribute('aria-label') || el.title || '').slice(0, 200),
                   enabled: !(el.disabled || el.classList.contains('disabled') || el.getAttribute('aria-disabled') === 'true'),
                   kind: kind, href: kind === 'link' ? el.getAttribute('href') : null, y: top(el) });
  });
  out.buttons = buttons;
  out.notifications = Array.from(document.querySelectorAll('.shiny-notification')).filter(vis).map(function(n) { return { text: txt(n), class: n.className }; });
  out.notifications_shown_since_last_capture = (window.__uxNotes || []).splice(0);
  out.modals = Array.from(document.querySelectorAll('.modal')).filter(vis).map(function(m) { return { id: m.id || null, text: txt(m.querySelector('.modal-content') || m) }; });
  out.alerts = Array.from(document.querySelectorAll('.alert, [role="alert"], .callout, .text-danger, .shiny-output-error, .shiny-output-error-validation')).filter(vis).map(function(a) { return { class: a.className, text: txt(a).slice(0, 2000) }; });
  var outputs = Array.from(document.querySelectorAll('.shiny-bound-output')).filter(vis);
  out.n_visible_outputs = outputs.length;
  out.problem_outputs = [];
  outputs.forEach(function(o) {
    var t = txt(o);
    var hasMedia = !!o.querySelector('img, canvas, iframe, svg, table, video, .dataTables_wrapper, .html-widget');
    var recalculating = o.classList.contains('recalculating');
    var error = o.classList.contains('shiny-output-error') || !!o.querySelector('.shiny-output-error') || /^Error[: ]/.test(t);
    var empty = t === '' && !hasMedia;
    if (recalculating || error || empty) out.problem_outputs.push({ id: o.id || null, status: [recalculating ? 'busy' : null, error ? 'error' : null, empty ? 'empty' : null].filter(Boolean), text: t.slice(0, 500) });
  });
  return JSON.stringify(out);
})()
)---"

uxState <- function(driver) {
  tryCatch(jsonlite::fromJSON(driver$get_js(uxStateJs, timeout = 30000), simplifyVector = FALSE), error = function(e) NULL)
}

# Quiet = no Shiny output or input event for `duration` ms (the test-mode state digest, which recalculates every 250 ms,
# is left out) and the page not continuously busy. Not shinytest2's wait_for_idle: with the digest a quiet window of
# 300 ms or more never occurs, and every wait ran to its limit (runs 51424543040, 51424548037, 51469078005).
uxIdleJs <- r"---(
(function(){
  var now=Date.now();
  if(!window.__uxHooked&&window.jQuery){
    window.__uxHooked=true; window.__uxLast=now; window.__uxName=''; window.__uxBusyAt=null;
    jQuery(document).on('shiny:value shiny:error shiny:recalculating shiny:inputchanged', function(e){
      var n=String(e.name||(e.target&&e.target.id)||'');
      if(n==='test_state_digest'||n.indexOf('.clientdata')===0){return;}
      window.__uxLast=Date.now(); window.__uxName=n;
    });
    var busy=function(){var b=document.documentElement.classList.contains('shiny-busy');
      if(b&&!window.__uxBusyAt){window.__uxBusyAt=Date.now();}else if(!b){window.__uxBusyAt=null;}};
    new MutationObserver(busy).observe(document.documentElement,{attributes:true,attributeFilter:['class']}); busy();
  }
  return JSON.stringify({quiet:now-(window.__uxLast||now), busy:window.__uxBusyAt?now-window.__uxBusyAt:0, last:window.__uxName||''});
})()
)---"

# Always returns by `timeout` (ms): TRUE when quiet for `duration` (ms). A timeout leaves what was still going on in
# .ux$idle_note.
uxIdle <- function(driver, duration = 500, timeout = 8000) {
  started <- Sys.time()
  end <- started + timeout / 1000
  state <- NULL
  repeat {
    state <- tryCatch(jsonlite::fromJSON(driver$get_js(uxIdleJs, timeout = 5000)), error = function(e) NULL)
    elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs")) * 1000
    if (!is.null(state) && elapsed >= duration && state$quiet >= duration && state$busy < 700) return(TRUE)
    if (Sys.time() >= end) break
    Sys.sleep(0.15)
  }
  # a page that keeps updating but is not continuously busy has not hung
  .ux$idle_hung <- is.null(state) || state$busy >= 700
  .ux$idle_note <- if (is.null(state)) "the page did not answer" else
    sprintf("busy for %.0f s without a break; last Shiny event %.0f s ago (%s)", state$busy / 1000, state$quiet / 1000, state$last)
  FALSE
}

# One timestamped line per step, to the console and to progress.log beside the results.
uxProgress <- function(...) {
  line <- paste0(format(Sys.time(), "%H:%M:%S"), " ", sprintf(...))
  cat(line, "\n", sep = "")
  flush(stdout())
  if (!is.null(.ux$dir)) cat(line, "\n", sep = "", file = file.path(.ux$dir, "progress.log"), append = TRUE)
}

# The driver's log entries and the app process's output, read directly: get_logs() binds one data frame per line on every
# call, so on a long route each capture took minutes.
uxLogParts <- function(driver) {
  private <- driver$.__enclos_env__$private
  lines <- function(method) if (is.null(private$shiny_process)) character() else readLines(private$shiny_process[[method]](), warn = FALSE)
  list(entries = private$logs, stdout = lines("get_output_file"), stderr = lines("get_error_file"))
}

# Console errors and app-process errors not reported by an earlier call.
uxNewConsole <- function(driver) {
  parts <- tryCatch(uxLogParts(driver), error = function(e) NULL)
  if (is.null(parts)) return(list())
  seen <- if (is.list(.ux$console_seen)) .ux$console_seen else list(entries = 0L, stdout = 0L, stderr = 0L)
  .ux$console_seen <- lapply(parts, length)
  beyond <- function(name) if (length(parts[[name]]) > seen[[name]]) parts[[name]][seq.int(seen[[name]] + 1L, length(parts[[name]]))] else NULL
  entries <- beyond("entries")
  field <- function(name) vapply(entries, function(e) as.character(e[[name]][[1L]]), "")
  err <- as.character(beyond("stderr"))
  out <- as.character(beyond("stdout"))
  location <- c(field("location"), rep("shiny", length(err) + length(out)))
  level <- c(tolower(field("level")), rep("stderr", length(err)), rep("stdout", length(out)))
  message <- c(field("message"), err, out)
  bad <- level %in% c("error", "severe", "throw") |
    grepl("uncaught|typeerror|referenceerror|syntaxerror|rangeerror|^Warning: Error in|^Error", message, ignore.case = TRUE, useBytes = TRUE)
  lapply(which(bad), function(i) list(location = location[[i]], level = level[[i]], message = substr(message[[i]], 1L, 2000L)))
}

uxPageKey <- function(state) {
  paste(vapply(state$tab_path, function(p) paste0(p$tabset, "=", p$value), ""), collapse = " > ")
}

uxPageTitle <- function(state) {
  if (!length(state$tab_path)) return("(no tabs)")
  paste(vapply(state$tab_path, function(p) trimws(p$title), ""), collapse = " > ")
}

uxNote <- function(state) {
  page <- uxPageTitle(state)
  for (ts in state$tabsets) for (tab in ts$tabs) {
    .ux$tabs_found[[paste(ts$id, tab$value, sep = "::")]] <- list(tabset = ts$id, value = tab$value, title = tab$title)
  }
  for (p in state$tab_path) .ux$seen_tabs <- union(.ux$seen_tabs, paste(p$tabset, p$value, sep = "::"))
  add <- function(kind, x) {
    key <- x$id %||% paste(page, x$label, sep = " :: ")
    if (identical(x$type %||% "", "radio")) key <- x$group %||% key
    if (is.null(.ux$controls_found[[key]])) {
      .ux$controls_found[[key]] <- list(key = key, id = x$id, kind = kind, label = x$label, page = page, ever_enabled = isTRUE(x$enabled))
    } else if (isTRUE(x$enabled)) {
      .ux$controls_found[[key]]$ever_enabled <- TRUE
    }
  }
  for (x in state$inputs) add(x$type %||% x$tag, x)
  for (x in state$buttons) add(x$kind, x)
}

# Not shinytest2's set_window_size: it waits for idle for up to 60 s, which the state digest never lets happen.
uxViewport <- function(driver, size) {
  tryCatch(driver$get_chromote_session()$Emulation$setDeviceMetricsOverride(width = size[[1L]], height = size[[2L]],
    deviceScaleFactor = 1, mobile = FALSE, timeout_ = 20), error = function(e) message("resize: ", conditionMessage(e)))
}

uxPng <- function(driver, file, width, height) {
  session <- driver$get_chromote_session()
  shot <- session$Page$captureScreenshot(format = "png", captureBeyondViewport = TRUE,
    clip = list(x = 0, y = 0, width = width, height = min(max(height, 768L), 16000L), scale = 1), timeout_ = 60)
  writeBin(jsonlite::base64_dec(shot$data), file)
}

# The light-theme image: the app fades between themes, so transitions are switched off (and the repaint waited for),
# otherwise the image shows a mixture of the two.
uxLightPng <- function(driver, file, height, dark) {
  driver$get_js(paste0("(function(){var s=document.createElement('style');s.id='ux-still';",
    "s.textContent='*,*:before,*:after{transition:none !important;animation:none !important}';document.head.appendChild(s);",
    "document.body.classList.remove('dark-mode');void document.body.offsetHeight;return true;})()"))
  Sys.sleep(0.8)
  uxPng(driver, file, 1440L, height)
  driver$get_js(sprintf("(function(){if(%s){document.body.classList.add('dark-mode');}var s=document.getElementById('ux-still');if(s){s.remove();}return true;})()",
    if (isTRUE(dark)) "true" else "false"))
  Sys.sleep(0.8)
}

#' One capture. Never throws. A state identical to the previous capture, with no new notification or console error, is
#' skipped.
uxShot <- function(driver, id, did = "", phase = "after", force = FALSE, settle = TRUE) {
  if (!isTRUE(.ux$active) || isTRUE(.ux$busy)) return(invisible(NULL))
  # past the route's capture budget only the forced captures (stage and page results) are still taken
  if (!force && as.numeric(Sys.time()) > .ux$deadline) {
    .ux$skipped_for_time <- .ux$skipped_for_time + 1L
    return(invisible(NULL))
  }
  started <- Sys.time()
  .ux$busy <- TRUE
  on.exit(.ux$busy <- FALSE)
  tryCatch({
    idle <- if (settle) uxIdle(driver) else NA
    state <- uxState(driver)
    if (is.null(state)) return(invisible(NULL))
    console <- uxNewConsole(driver)
    hash <- digest::digest(list(state$tab_path, gsub("[0-9]{2}:[0-9]{2}:[0-9]{2}", "", state$main_text), state$inputs, state$buttons, state$modals,
      lapply(state$notifications, `[[`, "text"), state$sidebar_text))
    uxNote(state)
    if (!force && identical(hash, .ux$last_hash) && !length(state$notifications_shown_since_last_capture) && !length(console)) {
      return(invisible(state))
    }
    .ux$last_hash <- hash
    .ux$seq <- .ux$seq + 1L
    stem <- sprintf("%03d_%s_%s", .ux$seq, substr(gsub("[^A-Za-z0-9_.-]+", "_", id), 1L, 80L), phase)
    page <- uxPageKey(state)
    pngs <- character()
    uxPng(driver, file.path(.ux$dir, paste0(stem, "@1440.png")), 1440L, state$page_height)
    pngs <- c(pngs, paste0(stem, "@1440.png"))
    if (!page %in% .ux$seen_pages) {
      .ux$seen_pages <- c(.ux$seen_pages, page)
      uxLightPng(driver, file.path(.ux$dir, paste0(stem, "@1440-light.png")), state$page_height, state$dark_mode)
      pngs <- c(pngs, paste0(stem, "@1440-light.png"))
    }
    uxViewport(driver, uxSizes[[2L]])
    uxIdle(driver, duration = 450, timeout = 8000)
    small <- uxState(driver)
    if (!is.null(small)) {
      uxPng(driver, file.path(.ux$dir, paste0(stem, "@1366.png")), 1366L, small$page_height)
      pngs <- c(pngs, paste0(stem, "@1366.png"))
      state$at_1366x768 <- list(page_height = small$page_height, page_width = small$page_width,
        buttons = lapply(small$buttons, function(b) list(id = b$id, label = b$label, y = b$y)))
      state$notifications_shown_since_last_capture <- c(state$notifications_shown_since_last_capture,
        small$notifications_shown_since_last_capture)
    }
    uxViewport(driver, uxSizes[[1L]])
    uxIdle(driver, duration = 450, timeout = 8000)
    state$console_new <- console
    if (length(state$modals) || length(state$notifications)) state$window <- tryCatch(list(contrast = uxBadContrast(driver),
      role = driver$get_js("(function(){var m=document.getElementById('shiny-modal');if(!m){return '';}return [m.getAttribute('role'),m.getAttribute('aria-modal'),(document.getElementById(m.getAttribute('aria-labelledby'))||{}).textContent,m.contains(document.activeElement)].join(' | ');})()")),
      error = function(e) list(error = conditionMessage(e)))
    state$capture <- list(seq = .ux$seq, step = id, phase = phase, did = did, settled_idle = idle, png = as.list(pngs),
      time = format(Sys.time(), "%H:%M:%S"))
    jsonlite::write_json(state, file.path(.ux$dir, paste0(stem, ".json")), auto_unbox = TRUE, null = "null", pretty = TRUE)
    .ux$index[[length(.ux$index) + 1L]] <- list(seq = .ux$seq, step = id, phase = phase, did = did, page = uxPageTitle(state),
      json = paste0(stem, ".json"), png = as.list(pngs), console_errors = length(console))
    jsonlite::write_json(.ux$index, file.path(.ux$dir, "index.json"), auto_unbox = TRUE, null = "null", pretty = TRUE)
    uxWriteInventory()
    uxProgress("capture %03d %s :: %s (%.1f s)", .ux$seq, uxPageTitle(state), substr(id, 1L, 60L),
      as.numeric(difftime(Sys.time(), started, units = "secs")))
    invisible(state)
  }, error = function(e) {
    message("capture failed at ", id, ": ", conditionMessage(e))
    tryCatch(uxViewport(driver, uxSizes[[1L]]), error = function(e2) NULL)
    invisible(NULL)
  })
}

uxClickTab <- function(driver, tabset, value) {
  script <- sprintf(
    paste0("(function(id,v){var ul=id==='sidebar'?document.querySelector('ul.sidebar-menu'):",
      "(document.getElementById(id)||document.querySelector('ul[data-tabsetid=\"'+id+'\"]'));if(!ul){return false;}",
      "var a=Array.from(ul.querySelectorAll('a[data-toggle=\"tab\"],a[data-bs-toggle=\"tab\"]')).filter(function(x){",
      "return (x.getAttribute('data-value')||(x.innerText||'').trim())===v;})[0];if(!a){return false;}a.click();return true;})(%s,%s)"),
    jsonlite::toJSON(tabset, auto_unbox = TRUE), jsonlite::toJSON(value, auto_unbox = TRUE))
  ok <- isTRUE(tryCatch(driver$get_js(script), error = function(e) FALSE))
  uxIdle(driver, duration = 450, timeout = 15000)
  ok
}

#' Visit every tab of every visible tabset, depth first, calling `fn(driver, state)` on each page. Each tabset's own
#' active tab is restored. With `reverse`, later tabs are visited first.
uxWalk <- function(driver, fn, reverse = FALSE, max_clicks = 200L) {
  handled <- character()
  clicks <- 0L
  visit <- function(depth) {
    state <- uxState(driver)
    if (is.null(state)) return(invisible())
    sets <- state$tabsets
    # the sidebar is visited after the page's own tabsets
    sets <- sets[order(vapply(sets, function(t) identical(t$id, "sidebar"), logical(1)))]
    for (ts in sets) {
      if (is.null(ts$id) || ts$id %in% handled) next
      handled <<- c(handled, ts$id)
      active <- Filter(function(t) isTRUE(t$active), ts$tabs)
      original <- if (length(active)) active[[1L]]$value else NULL
      tabs <- if (reverse) rev(ts$tabs) else ts$tabs
      for (tab in tabs) {
        if (clicks >= max_clicks) return(invisible())
        clicks <<- clicks + 1L
        if (!uxClickTab(driver, ts$id, tab$value)) next
        current <- uxState(driver)
        if (is.null(current)) return(invisible())
        uxNote(current)
        fn(driver, current)
        if (depth < 6L) visit(depth + 1L)
      }
      if (!is.null(original)) uxClickTab(driver, ts$id, original)
    }
  }
  visit(1L)
  invisible(NULL)
}

uxWriteInventory <- function(extra = list()) {
  if (!isTRUE(.ux$active)) return(invisible(NULL))
  tabs <- lapply(names(.ux$tabs_found), function(key) {
    x <- .ux$tabs_found[[key]]
    list(tabset = x$tabset, value = x$value, title = x$title, captured = key %in% .ux$seen_tabs)
  })
  jsonlite::write_json(c(list(pages_captured = as.list(.ux$seen_pages), tabs = tabs,
    controls = unname(.ux$controls_found), captures = length(.ux$index),
    intermediate_captures_skipped_for_time = .ux$skipped_for_time), extra),
    file.path(.ux$dir, "inventory.json"), auto_unbox = TRUE, null = "null", pretty = TRUE)
}
