# UX capture for the browser lanes (opt-in; tests only). Active only when MULTISCHOLAR_UX_CAPTURE_DIR is set and a lane
# has been started with uxCaptureStart(); otherwise every function here returns at once and the lanes run unchanged.
# The capture is read-only on the app: it reads the DOM and takes screenshots; the only interaction is the tab
# navigation of uxCaptureTour(). Each capture is a full-page PNG plus a JSON of what the page shows (tab path, text,
# inputs with label/help/value/enabled, buttons, notifications/modals/alerts, empty/busy/error outputs, console errors).
# Files sort in journey order: <dir>/<lane>/<seq>_<step>_<phase>.png|json, with index.json and coverage.json per lane.

.ux <- new.env(parent = emptyenv())
.ux$active <- FALSE

uxCaptureActive <- function() isTRUE(.ux$active)

uxCaptureStart <- function(driver, lane_id) {
  root <- Sys.getenv("MULTISCHOLAR_UX_CAPTURE_DIR")
  if (!nzchar(root)) {
    return(invisible(FALSE))
  }
  dir <- file.path(root, lane_id)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  .ux$dir <- normalizePath(dir, mustWork = FALSE)
  .ux$lane <- lane_id
  .ux$seq <- 0L
  .ux$index <- list()
  .ux$seen_tabs <- character()
  .ux$tabs_found <- list()
  .ux$console_seen <- 0L
  .ux$completed <- FALSE
  .ux$active <- TRUE
  tryCatch(driver$get_js(uxCaptureJs), error = function(e) NULL) # installs the notification observer (read-only)
  invisible(TRUE)
}

uxCaptureWriteIndex <- function() {
  jsonlite::write_json(
    list(lane = .ux$lane, lane_completed = .ux$completed, captures = .ux$index),
    file.path(.ux$dir, "index.json"),
    auto_unbox = TRUE, null = "null", pretty = TRUE
  )
}

uxCaptureJs <- r"---(
(function() {
  if (!window.__uxObs) {
    window.__uxNotes = [];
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
  var out = {};
  out.title = document.title;
  out.url = location.href;
  out.viewport = { width: window.innerWidth, height: window.innerHeight };
  out.page_height = Math.max(document.documentElement.scrollHeight, document.body.scrollHeight);
  out.app_busy = document.documentElement.classList.contains('shiny-busy');
  // Tabsets (tabs and the sidebar menu): visible ones, their tabs and the active one.
  var tabsets = [];
  document.querySelectorAll('ul.nav[data-tabsetid], ul.sidebar-menu[id], ul.nav.shiny-tab-input').forEach(function(ul) {
    if (!vis(ul) || tabsets.some(function(t) { return t.node === ul; })) return;
    var tabs = [];
    ul.querySelectorAll('a[data-toggle="tab"], a[data-bs-toggle="tab"]').forEach(function(a) {
      var li = a.closest('li');
      tabs.push({ value: a.getAttribute('data-value') || txt(a), title: txt(a), active: !!(li && li.classList.contains('active')) || a.classList.contains('active'),
                  disabled: !!(li && li.classList.contains('disabled')) });
    });
    if (tabs.length) tabsets.push({ node: ul, id: ul.id || ul.getAttribute('data-tabsetid'), tabs: tabs });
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
  // Visible main content text.
  var main = document.querySelector('.content-wrapper') || document.body;
  out.main_text = txt(main).slice(0, 60000);
  out.sidebar_text = txt(document.querySelector('.main-sidebar'));
  // Inputs.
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
    if (box) {
      [box.nextElementSibling, box.previousElementSibling].forEach(function(sib) {
        if (sib && sib.matches && sib.matches('.help-block, .form-text, .help-text, small.text-muted, span.help-block')) parts.push('[adjacent] ' + txt(sib));
      });
    }
    var d = el.getAttribute('aria-describedby');
    if (d) d.split(/\s+/).forEach(function(i) { var h = document.getElementById(i); if (h) parts.push(txt(h)); });
    var ti = el.getAttribute('title') || el.getAttribute('data-original-title');
    if (ti) parts.push('[tooltip] ' + ti);
    if (el.getAttribute('placeholder')) parts.push('[placeholder] ' + el.getAttribute('placeholder'));
    return Array.from(new Set(parts)).join(' | ');
  }
  var inputs = [];
  document.querySelectorAll('input, select, textarea').forEach(function(el) {
    if (el.type === 'hidden' || el.closest('.selectize-control') || el.closest('.irs') && !el.classList.contains('irs-hidden-input') && el.type !== 'text') return;
    var box = el.closest('.shiny-input-container, .form-group') || el;
    var probe = el;
    if (el.classList.contains('selectized')) probe = el.nextElementSibling || box;
    if (el.type === 'file' || el.classList.contains('irs-hidden-input') || el.type === 'checkbox' || el.type === 'radio') probe = box;
    if (!vis(probe)) return;
    var rec = { id: el.id || el.name || null, tag: el.tagName.toLowerCase(), type: el.type || null, label: labelFor(el), help: helpFor(el),
                enabled: !(el.disabled || box.classList.contains('shiny-input-disabled') || el.readOnly && el.type !== 'text') };
    if (el.tagName === 'SELECT') {
      rec.value = Array.from(el.selectedOptions).map(function(o) { return o.value; });
      rec.value_text = Array.from(el.selectedOptions).map(function(o) { return txt(o); });
      rec.n_options = el.options.length;
    } else if (el.type === 'checkbox' || el.type === 'radio') {
      rec.checked = el.checked; rec.value = el.value; rec.group = el.name || null;
    } else if (el.type === 'file') {
      rec.value = Array.from(el.files || []).map(function(f) { return f.name; });
      var fn = box.querySelector('input[type=text]'); rec.value_text = fn ? fn.value : '';
    } else { rec.value = el.value; }
    inputs.push(rec);
  });
  out.inputs = inputs;
  // Buttons and download links.
  var buttons = [];
  document.querySelectorAll('button, input[type=button], input[type=submit], a.btn, a.action-button, a.shiny-download-link, .action-button').forEach(function(el) {
    if (!vis(el) || el.closest('.sidebar-menu, .nav-tabs, .nav-pills, .selectize-control, .dataTables_paginate') || el.getAttribute('data-toggle') === 'tab') return;
    if (buttons.some(function(b) { return b.node === el; })) return;
    buttons.push({ node: el, id: el.id || null, label: txt(el) || el.value || el.getAttribute('aria-label') || el.title || '',
                   enabled: !(el.disabled || el.classList.contains('disabled') || el.getAttribute('aria-disabled') === 'true'),
                   kind: el.classList.contains('shiny-download-link') ? 'download' : 'button' });
  });
  out.buttons = buttons.map(function(b) { return { id: b.id, label: b.label, enabled: b.enabled, kind: b.kind }; });
  // Notifications, modals, alerts.
  out.notifications = Array.from(document.querySelectorAll('.shiny-notification')).filter(vis).map(function(n) { return { text: txt(n), class: n.className }; });
  out.notifications_shown_since_last_capture = (window.__uxNotes || []).splice(0);
  out.modals = Array.from(document.querySelectorAll('.modal')).filter(vis).map(function(m) { return { id: m.id || null, text: txt(m.querySelector('.modal-content') || m) }; });
  out.alerts = Array.from(document.querySelectorAll('.alert, [role="alert"], .callout, .text-danger, .shiny-output-error')).filter(vis).map(function(a) { return { class: a.className, text: txt(a).slice(0, 2000) }; });
  // Outputs: counts and the ones that are empty, busy or in error.
  var outputs = Array.from(document.querySelectorAll('.shiny-bound-output')).filter(vis);
  out.n_visible_outputs = outputs.length;
  out.problem_outputs = [];
  outputs.forEach(function(o) {
    var t = txt(o);
    var hasMedia = !!o.querySelector('img, canvas, iframe, svg, table, video, .dataTables_wrapper, .html-widget');
    var recalculating = o.classList.contains('recalculating');
    var error = o.classList.contains('shiny-output-error') || !!o.querySelector('.shiny-output-error') || /^Error[: ]/.test(t);
    var empty = t === '' && !hasMedia;
    if (recalculating || error || empty) out.problem_outputs.push({ id: o.id || null, class: o.className, status: [recalculating ? 'busy' : null, error ? 'error' : null, empty ? 'empty' : null].filter(Boolean), text: t.slice(0, 500) });
  });
  return JSON.stringify(out);
})()
)---"

uxCaptureConsole <- function(driver) {
  logs <- tryCatch(driver$get_logs(), error = function(e) NULL)
  if (is.null(logs) || NROW(logs) == 0L) {
    return(list(total_entries = 0L, new_errors = list()))
  }
  logs <- as.data.frame(logs, stringsAsFactors = FALSE)
  level <- tolower(as.character(logs$level %||% ""))
  message <- as.character(logs$message %||% "")
  js_error <- grepl("\\b(uncaught|typeerror|referenceerror|syntaxerror|rangeerror|securityerror)\\b", message, ignore.case = TRUE)
  is_error <- level %in% c("error", "severe") | js_error
  first_new <- .ux$console_seen + 1L
  .ux$console_seen <- nrow(logs)
  rows <- if (first_new <= nrow(logs)) which(is_error & seq_len(nrow(logs)) >= first_new) else integer()
  list(
    total_entries = nrow(logs),
    new_errors = lapply(rows, function(i) list(location = as.character(logs$location[[i]] %||% ""), level = level[[i]], message = message[[i]]))
  )
}

#' Navigation only: shows the page that holds the control `input_id` (opens the tab panes around it). Used where a lane
#' sets a sub-tab by a name the UI no longer has (the control still exists in its hidden pane).
uxCaptureShowControl <- function(driver, input_id) {
  if (!uxCaptureActive()) {
    return(invisible(NULL))
  }
  script <- sprintf(
    "(function(id){var el=document.getElementById(id);if(!el){return 'missing';}var pane=el.closest('.tab-pane');var n=0;while(pane){if(!pane.classList.contains('active')){var a=document.querySelector('a[href=\"#'+pane.id+'\"]');if(a){a.click();n++;}}pane=pane.parentElement?pane.parentElement.closest('.tab-pane'):null;}return n;})(%s)",
    jsonlite::toJSON(input_id, auto_unbox = TRUE)
  )
  tryCatch(driver$get_js(script), error = function(e) NULL)
  tryCatch(driver$wait_for_idle(duration = 300, timeout = 2000), error = function(e) NULL)
  invisible(NULL)
}

uxCaptureTabKey <- function(tabset, value) paste(tabset, value, sep = "::")

#' One capture: PNG + JSON. Never throws: a capture failure is recorded in the index and the lane carries on.
uxCaptureShot <- function(driver, id, phase = c("landing", "before", "filled", "after", "tour"), did = "", kind = "action",
                          settle = TRUE) {
  if (!uxCaptureActive()) {
    return(invisible(NULL))
  }
  phase <- match.arg(phase)
  .ux$seq <- .ux$seq + 1L
  stem <- sprintf("%03d_%s_%s", .ux$seq, gsub("[^A-Za-z0-9_.-]+", "_", id), phase)
  record <- list(seq = .ux$seq, step = id, kind = kind, phase = phase, did = did, png = paste0(stem, ".png"), json = paste0(stem, ".json"),
                 time = format(Sys.time(), "%H:%M:%S"))
  tryCatch({
    idle <- TRUE
    if (isTRUE(settle)) {
      idle <- tryCatch({ driver$wait_for_idle(duration = 300, timeout = 2000); TRUE }, error = function(e) FALSE)
    }
    record$settled_idle <- idle
    state <- jsonlite::fromJSON(driver$get_js(uxCaptureJs), simplifyVector = FALSE)
    state$console <- uxCaptureConsole(driver)
    state$capture <- record
    for (path in state$tab_path) {
      .ux$seen_tabs <- union(.ux$seen_tabs, uxCaptureTabKey(path$tabset, path$value))
    }
    for (ts in state$tabsets) {
      for (tab in ts$tabs) {
        key <- uxCaptureTabKey(ts$id, tab$value)
        .ux$tabs_found[[key]] <- list(tabset = ts$id, value = tab$value, title = tab$title)
      }
    }
    height <- min(max(as.integer(state$page_height %||% 900L), 900L), 20000L)
    session <- driver$get_chromote_session()
    shot <- session$Page$captureScreenshot(
      format = "png", captureBeyondViewport = TRUE,
      clip = list(x = 0, y = 0, width = 1440, height = height, scale = 1)
    )
    writeBin(jsonlite::base64_dec(shot$data), file.path(.ux$dir, record$png))
    jsonlite::write_json(state, file.path(.ux$dir, record$json), auto_unbox = TRUE, null = "null", pretty = TRUE)
    record$tab_path <- I(vapply(state$tab_path, function(p) p$title, ""))
    record$page_height <- height
    record$console_errors_new <- length(state$console$new_errors)
  }, error = function(e) {
    record$capture_error <<- conditionMessage(e)
  })
  .ux$index[[length(.ux$index) + 1L]] <- record
  tryCatch(uxCaptureWriteIndex(), error = function(e) NULL)
  invisible(record)
}

#' Before/after around an expression: the page as first landed, then the settled result.
uxCaptureStep <- function(driver, id, did, expr, kind = "action") {
  uxCaptureShot(driver, id, "before", did, kind)
  value <- force(expr)
  uxCaptureShot(driver, id, "after", did, kind)
  invisible(value)
}

# Read-only navigation: every tab of every visible tabset, depth first, restoring each tabset's own active tab. A tab the
# lane never showed is captured (phase tour). Returns nothing; coverage.json is written by uxCaptureFinish().
uxCaptureTour <- function(driver, max_clicks = 120L) {
  if (!uxCaptureActive()) {
    return(invisible(NULL))
  }
  handled <- character()
  clicks <- 0L
  click_tab <- function(tabset, value) {
    script <- sprintf(
      "(function(){var ul=document.getElementById(%s);if(!ul){return false;}var a=Array.from(ul.querySelectorAll('a[data-toggle=\"tab\"],a[data-bs-toggle=\"tab\"]')).filter(function(x){return (x.getAttribute('data-value')||(x.innerText||'').trim())===%s;})[0];if(!a){return false;}a.click();return true;})()",
      jsonlite::toJSON(tabset, auto_unbox = TRUE), jsonlite::toJSON(value, auto_unbox = TRUE)
    )
    ok <- isTRUE(tryCatch(driver$get_js(script), error = function(e) FALSE))
    tryCatch(driver$wait_for_idle(duration = 400, timeout = 15000), error = function(e) NULL)
    ok
  }
  visible_tabsets <- function() {
    s <- tryCatch(jsonlite::fromJSON(driver$get_js(uxCaptureJs), simplifyVector = FALSE), error = function(e) NULL)
    if (is.null(s)) list() else s$tabsets
  }
  visit <- function(depth) {
    for (ts in visible_tabsets()) {
      if (is.null(ts$id) || ts$id %in% handled) next
      handled <<- c(handled, ts$id)
      active <- Filter(function(t) isTRUE(t$active), ts$tabs)
      original <- if (length(active)) active[[1L]]$value else NULL
      for (tab in ts$tabs) {
        if (clicks >= max_clicks) return(invisible())
        clicks <<- clicks + 1L
        if (!click_tab(ts$id, tab$value)) next
        key <- uxCaptureTabKey(ts$id, tab$value)
        if (!(key %in% .ux$seen_tabs)) {
          uxCaptureShot(driver, paste0("tour_", ts$id, "_", tab$value), "tour",
            sprintf("navigation only: opened tab '%s' of '%s'; the lane never showed it", tab$title, ts$id), kind = "tour")
        } else {
          .ux$seen_tabs <- union(.ux$seen_tabs, key)
        }
        if (depth < 6L) visit(depth + 1L)
      }
      if (!is.null(original)) click_tab(ts$id, original)
    }
  }
  tryCatch(visit(1L), error = function(e) NULL)
  invisible(NULL)
}

uxCaptureFinish <- function(driver, completed = FALSE) {
  if (!uxCaptureActive()) {
    return(invisible(NULL))
  }
  .ux$completed <- isTRUE(completed)
  tryCatch(uxCaptureTour(driver), error = function(e) NULL)
  found <- .ux$tabs_found
  coverage <- lapply(names(found), function(key) {
    x <- found[[key]]
    list(tabset = x$tabset, value = x$value, title = x$title, captured = key %in% .ux$seen_tabs)
  })
  jsonlite::write_json(list(lane = .ux$lane, lane_completed = .ux$completed, discovered_tabs = coverage),
    file.path(.ux$dir, "coverage.json"), auto_unbox = TRUE, pretty = TRUE)
  tryCatch(uxCaptureWriteIndex(), error = function(e) NULL)
  .ux$active <- FALSE
  invisible(NULL)
}
