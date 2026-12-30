# UX audit, round two, lane "shell", in the real app: real key presses, what is on the page, contrast in both themes, and
# the files of the first project on disk.

skip_if_no_e2e_browser()

uxfOmics <- c("proteomics", "metabolomics", "transcriptomics", "lipidomics")
uxfBase <- normalizePath(withr::local_tempdir(.local_envir = testthat::teardown_env()), winslash = "/")
uxfDriver <- e2e_new_app_driver("ux-fix2-shell", launch_surface = "run_app", width = 1366L, height = 768L)
withr::defer(uxfDriver$stop(), testthat::teardown_env())

uxfJs <- function(code, driver = uxfDriver) driver$get_js(code)
uxfWait <- function(condition, seconds = 40) {
  started <- Sys.time()
  while (!isTRUE(tryCatch(condition(), error = function(e) FALSE)) &&
         as.numeric(difftime(Sys.time(), started, units = "secs")) < seconds) Sys.sleep(0.25)
  isTRUE(tryCatch(condition(), error = function(e) FALSE))
}
uxfKey <- function(key, vk, text = NULL, driver = uxfDriver) {
  input <- driver$get_chromote_session()$Input
  down <- list(type = if (is.null(text)) "rawKeyDown" else "keyDown", key = key, code = key, windowsVirtualKeyCode = vk)
  if (!is.null(text)) down$text <- text
  do.call(input$dispatchKeyEvent, down)
  input$dispatchKeyEvent(type = "keyUp", key = key, code = key, windowsVirtualKeyCode = vk)
  Sys.sleep(0.15)
}
uxfTab <- function() uxfKey("Tab", 9L)
uxfEnter <- function() uxfKey("Enter", 13L, "\r")
uxfEscape <- function() uxfKey("Escape", 27L)
uxfRight <- function() uxfKey("ArrowRight", 39L)
# Tab until the focused element matches the selector.
uxfTabTo <- function(selector, limit = 60L) {
  for (i in seq_len(limit)) {
    uxfTab()
    if (isTRUE(uxfJs(sprintf("!!(document.activeElement && document.activeElement.matches(%s))",
      jsonlite::toJSON(selector, auto_unbox = TRUE))))) return(TRUE)
  }
  FALSE
}
uxfText <- function(selector, driver = uxfDriver) {
  uxfJs(sprintf("(document.querySelector(%s) || {textContent: ''}).textContent", jsonlite::toJSON(selector, auto_unbox = TRUE)), driver)
}
uxfShown <- function(selector) {
  uxfJs(sprintf("Array.from(document.querySelectorAll(%s)).filter(function(e) { return e.offsetParent !== null; }).length",
    jsonlite::toJSON(selector, auto_unbox = TRUE)))
}
# Contrast of every visible text against what is behind it (WCAG 2). Step bar labels are G5-11's and are left out.
uxfContrast <- "
(function() {
  function rgb(s) { var m = s.match(/[0-9.]+/g); return m ? m.map(Number) : [0, 0, 0, 0]; }
  function lum(c) {
    var v = c.slice(0, 3).map(function(x) { x /= 255; return x <= 0.03928 ? x / 12.92 : Math.pow((x + 0.055) / 1.055, 2.4); });
    return 0.2126 * v[0] + 0.7152 * v[1] + 0.0722 * v[2];
  }
  function behind(el) {
    for (; el; el = el.parentElement) {
      var s = getComputedStyle(el);
      if (s.backgroundImage !== 'none') return null;
      var c = rgb(s.backgroundColor);
      if (c.length < 4 || c[3] > 0.5) return c;
    }
    return [255, 255, 255];
  }
  var bad = [];
  document.querySelectorAll('body *').forEach(function(el) {
    var own = Array.from(el.childNodes).filter(function(n) { return n.nodeType === 3 && n.textContent.trim(); });
    if (!own.length || el.offsetParent === null) return;
    if (el.closest('.sr-only, .msr-visually-hidden, .workflow-stepper, script, style, [disabled], .disabled, .shiny-busy-indicator')) return;
    var s = getComputedStyle(el);
    if (s.visibility !== 'visible' || Number(s.opacity) === 0) return;
    // Text whose own ancestor clips it to zero area is not drawn: nobody can read it, so it has no contrast to meet.
    // The ancestor must be positioned, or an absolutely placed child would escape its clipping. (The dropdown library
    // keeps the span it measures widths with in such a box.)
    for (var p = el.parentElement; p; p = p.parentElement) {
      var ps = getComputedStyle(p);
      if ((p.offsetWidth === 0 || p.offsetHeight === 0) && ps.overflow === 'hidden' && ps.position !== 'static') {
        var rg = document.createRange(); rg.selectNodeContents(el); var rc = rg.getClientRects(), vis = 0, inv = 0;
        for (var q = 0; q < rc.length; q++) { var x = rc[q].left + rc[q].width/2, y = rc[q].top + rc[q].height/2;
          if (rc[q].width > 0 && rc[q].height > 0 && x >= 0 && y >= 0 && x < innerWidth && y < innerHeight) { inv++;
            var at = document.elementFromPoint(x, y); if (at && (at === el || el.contains(at))) vis++; } }
        (window.uxfSkip = window.uxfSkip || []).push((p.id || p.className) + ' | ' + el.tagName + '.' + el.className + ' | ' + own[0].textContent.trim().slice(0, 30) + ' | inview ' + inv + ' visible ' + vis);
        return; }
    }
    var bg = behind(el);
    if (!bg) return;
    var a = lum(rgb(s.color)), b = lum(bg);
    var ratio = (Math.max(a, b) + 0.05) / (Math.min(a, b) + 0.05);
    var size = parseFloat(s.fontSize);
    var need = (size >= 24 || (size >= 18.66 && Number(s.fontWeight) >= 700)) ? 3 : 4.5;
    if (ratio < need) bad.push(ratio.toFixed(2) + ' <' + el.tagName + ' class=\"' + el.className + '\"> ' + own[0].textContent.trim().slice(0, 50));
  });
  return Array.from(new Set(bad)).slice(0, 40).join('\\n');
})()"
# The parts the audit named, put on the open page so that they are measured whether or not a step drew them.
uxfSamples <- "
(function() {
  var old = document.getElementById('uxf-samples'); if (old) old.remove();
  var host = document.querySelector('.tab-pane.active') || document.querySelector('.content-wrapper section.content');
  var div = document.createElement('div'); div.id = 'uxf-samples';
  var html = '<ul><li>A limitation of this model</li></ul><table class=\"table table-striped\"><tbody><tr><td>Variance one</td></tr><tr><td>Variance two</td></tr></tbody></table><ol><li>Numbered</li></ol>';
  ['primary', 'success', 'danger', 'warning', 'info', 'default'].forEach(function(k) { html += '<button class=\"btn btn-default btn-' + k + '\">Button ' + k + '</button> '; });
  ['info', 'success', 'warning', 'danger'].forEach(function(k) { html += '<div class=\"alert alert-' + k + '\">Message ' + k + ' <p>and a paragraph</p></div>'; });
  html += '<p class=\"text-muted\">Muted</p><span class=\"help-block\">Help</span><a href=\"#\">A link</a><ul class=\"nav nav-pills\"><li class=\"active\"><a href=\"#\">Open tab</a></li><li><a href=\"#\">Other tab</a></li></ul>';
  html += '<div class=\"box\"><div class=\"box-body\">In a box<ul><li>Listed in a box</li></ul></div></div><div class=\"well\">In a well</div>';
  div.innerHTML = html; host.appendChild(div);
})()"
uxfTheme <- function(dark) {
  uxfDriver$run_js(sprintf("if (document.body.classList.contains('dark-mode') !== %s) toggleDarkMode();", tolower(dark)))
  Sys.sleep(1)
}
uxfExpectContrast <- function(where) {
  for (dark in c(TRUE, FALSE)) {
    uxfTheme(dark)
    uxfDriver$run_js(uxfSamples)
    Sys.sleep(0.6)
    expect_identical(uxfJs(uxfContrast), "", info = paste(where, if (dark) "dark" else "light"))
    cat("AUD skip ", where, dark, uxfJs("(function() { var r = Array.from(new Set(window.uxfSkip || [])); window.uxfSkip = []; return r.length + ' :: ' + r.join(' ## '); })()"), "\n", file = stderr())
    uxfDriver$run_js("document.getElementById('uxf-samples').remove();")
  }
  uxfTheme(TRUE)
}
uxfHashes <- function(folder) {
  files <- sort(list.files(folder, recursive = TRUE, full.names = TRUE, all.files = TRUE))
  tools::md5sum(files)
}

test_that("the contrast check finds visible low-contrast text and leaves out only what is clipped to nothing", {
  expect_true(uxfWait(function() uxfJs("!!document.getElementById('msr-announce')")))
  uxfDriver$run_js("
    var box = document.createElement('div'); box.id = 'uxf-counter';
    var low = 'color:#bbbbbb;background:#ffffff';
    box.innerHTML = '<p style=\"' + low + '\">Counter seen</p>' +
      '<div style=\"position:relative;width:200px;height:20px;overflow:hidden\"><span style=\"' + low + '\">Counter boxed</span></div>' +
      '<div style=\"position:absolute;width:0;height:0;overflow:hidden\"><span style=\"position:absolute;' + low + '\">Counter clipped</span></div>' +
      '<div style=\"position:relative;width:0;height:0;overflow:hidden\"><div style=\"position:fixed;top:5px;left:5px;z-index:99999\"><span style=\"' + low + '\">Counter fixed</span></div></div>' +
      '<div style=\"width:0;height:0;overflow:hidden\"><span style=\"position:absolute;top:0;left:0;' + low + '\">Counter escaped</span></div>';
    document.body.appendChild(box);")
  found <- uxfJs(uxfContrast)
  uxfDriver$run_js("document.getElementById('uxf-counter').remove();")
  cat("AUD contrast counter: ", found, "\n", file = stderr())
  expect_match(found, "Counter seen", fixed = TRUE)
  expect_match(found, "Counter boxed", fixed = TRUE)
  expect_no_match(found, "Counter clipped", fixed = TRUE)
})

test_that("G5-02: a project is started with the keyboard alone", {
  expect_true(uxfWait(function() uxfJs("!!document.getElementById('msr-announce')")))
  uxfExpectContrast("Home")
  for (omic in uxfOmics) {
    expect_true(uxfTabTo(paste0("#", omic, "_box")), info = omic)
    uxfEnter()
    expect_true(uxfWait(function() uxfJs(sprintf("document.getElementById('%s_box').getAttribute('aria-pressed')", omic)) == "true"),
      info = omic)
  }
  expect_match(uxfJs("getComputedStyle(document.getElementById('proteomics_box'), '::after').content"), "Selected")
  expect_equal(uxfShown(".integration-auto-note"), 1)
  expect_true(uxfTabTo("#start_analysis"))
  uxfEnter()
  expect_true(uxfWait(function() uxfShown("#experiment_label") == 1))
  # G5-09: a window with a name; Escape is Cancel; the focus goes back.
  Sys.sleep(1)
  expect_identical(uxfJs("document.getElementById('shiny-modal').getAttribute('role')"), "dialog")
  expect_true(uxfJs("!!document.getElementById(document.getElementById('shiny-modal').getAttribute('aria-labelledby'))"))
  Sys.sleep(1)
  uxfEscape()
  expect_true(uxfWait(function() uxfShown("#experiment_label") == 0))
  expect_true(uxfWait(function() uxfJs("document.activeElement.id") == "start_analysis"))
  uxfEnter()
  expect_true(uxfWait(function() uxfShown("#experiment_label") == 1))
  uxfDriver$set_inputs(experiment_label = "first", project_dir = uxfBase, wait_ = FALSE)
  Sys.sleep(1)
  expect_true(uxfTabTo("#confirm_setup"))
  uxfEnter()
  expect_true(uxfWait(function() uxfJs("!!document.getElementById('shiny-tab-integration_tab')"), 120))
  Sys.sleep(5)
})

test_that("G2-04 and G5-10: every menu entry shows one page and only that one, and is the marked one", {
  for (omic in c(uxfOmics, "integration")) {
    uxfDriver$run_js(sprintf("document.querySelector('.sidebar-menu a[data-value=\"%s_tab\"]').click();", omic))
    Sys.sleep(1.5)
    expect_equal(uxfShown(".tab-pane[id^=shiny-tab-]"), 1, info = omic)
    expect_equal(uxfShown(paste0("#shiny-tab-", omic, "_tab")), 1, info = omic)
    expect_equal(uxfShown("#start_analysis"), 0, info = omic)
    expect_identical(uxfJs("Array.from(document.querySelectorAll('.sidebar-menu a[aria-current=page]')).map(function(a) { return a.getAttribute('data-value'); }).join(',')"),
      paste0(omic, "_tab"), info = omic)
    expect_equal(uxfJs("Array.from(document.querySelectorAll('.tab-pane.active h2')).filter(function(h) { return h.offsetParent !== null && h.textContent.indexOf('Workflow') >= 0; }).length"),
      1, info = omic)
    expect_equal(uxfShown(".tab-pane.active [role=heading][aria-level='1']"), 1, info = omic)
    uxfExpectContrast(omic)
  }
})

test_that("G5-03: a workflow tab that was opened once is reached again with the arrow keys", {
  uxfDriver$run_js("document.querySelector('.sidebar-menu a[data-value=\"metabolomics_tab\"]').click();")
  Sys.sleep(1)
  links <- "#shiny-tab-metabolomics_tab ul.nav-pills > li > a[data-value]"
  count <- uxfShown(links)
  expect_gte(count, 5)
  for (i in seq_len(count)) {
    uxfDriver$run_js(sprintf("document.querySelectorAll('%s')[%d].click();", links, i - 1L))
    Sys.sleep(0.5)
  }
  uxfDriver$run_js(sprintf("document.querySelectorAll('%s')[0].click(); document.querySelectorAll('%s')[0].focus();", links, links))
  Sys.sleep(0.5)
  visited <- uxfJs("document.activeElement.getAttribute('data-value')")
  for (i in seq_len(count - 1L)) {
    uxfRight()
    Sys.sleep(0.4)
    visited <- c(visited, uxfJs("document.activeElement.getAttribute('data-value')"))
  }
  expect_equal(length(unique(visited)), count, info = paste(visited, collapse = " "))
  expect_identical(uxfJs(sprintf("document.querySelector('%s').closest('ul').getAttribute('role')", links)), "tablist")
})

test_that("G5-06: every Tab stop shows where it is, in both themes", {
  missing <- "
  (function() {
    var el = document.activeElement;
    if (!el || el === document.body) return '';
    var seen = [el, el.closest('.btn-file'), el.closest('.selectize-input'), el.closest('.irs')].some(function(x) {
      if (!x) return false;
      var s = getComputedStyle(x);
      return s.outlineStyle !== 'none' && parseFloat(s.outlineWidth) >= 2;
    });
    if (seen || el.closest('.irs, .html-widget')) return '';
    return el.tagName + ' ' + el.id + ' ' + el.className;
  })()"
  for (dark in c(TRUE, FALSE)) {
    uxfTheme(dark)
    uxfDriver$run_js("document.activeElement.blur();")
    stops <- character()
    for (i in seq_len(35L)) {
      uxfTab()
      stops <- c(stops, uxfJs(missing))
    }
    expect_identical(unique(stops[nzchar(stops)]), character(), info = if (dark) "dark" else "light")
  }
  uxfTheme(TRUE)
})

test_that("G5-08: a message is announced and its close mark works from the keyboard", {
  uxfDriver$run_js("document.querySelector('.sidebar-menu a[data-value=\"home\"]').click();")
  Sys.sleep(1)
  # G4-05: nothing is imported, so the tile unticks and ticks again; the menu follows.
  entry <- ".sidebar-menu a[data-value='lipidomics_tab']"
  uxfDriver$run_js("document.getElementById('lipidomics_box').click();")
  expect_true(uxfWait(function() uxfShown(entry) == 0), info = "unticked")
  uxfDriver$run_js("document.getElementById('lipidomics_box').click();")
  expect_true(uxfWait(function() uxfShown(entry) == 1), info = "ticked again")
  uxfDriver$run_js("Shiny.notifications.show({html: 'A test message', duration: null, closeButton: true});")
  expect_true(uxfWait(function() grepl("A test message", uxfText("#msr-announce"))))
  uxfDriver$run_js("document.querySelector('.shiny-notification-close').focus();")
  expect_identical(uxfJs("document.activeElement.getAttribute('aria-label')"), "Close message")
  before <- uxfShown(".shiny-notification")
  uxfEnter()
  expect_true(uxfWait(function() uxfJs("document.querySelectorAll('.shiny-notification').length") < max(before, 1)))
})

test_that("G4-02, G4-07: buttons hold their texts; the log box is only its header until opened", {
  for (omic in c(uxfOmics, "integration")) {
    uxfDriver$run_js(sprintf("document.querySelector('.sidebar-menu a[data-value=\"%s_tab\"]').click();", omic))
    Sys.sleep(1)
    expect_identical(uxfJs("Array.from(document.querySelectorAll('.btn')).filter(function(b) { return b.offsetParent !== null && b.scrollWidth > b.clientWidth + 1; }).map(function(b) { return b.textContent.trim(); }).join(' | ')"),
      "", info = omic)
  }
  height <- "document.getElementById('log-terminal-wrapper').offsetHeight"
  only_header <- paste0(height, " - document.getElementById('log-terminal-header').offsetHeight")
  expect_lte(uxfJs(only_header), 2)
  uxfDriver$run_js("document.getElementById('log-terminal-header').focus();")
  uxfEnter()
  expect_true(uxfWait(function() uxfJs(height) > 100))
  expect_identical(uxfJs("document.getElementById('log-terminal-header').getAttribute('aria-expanded')"), "true")
  uxfEnter()
  expect_true(uxfWait(function() uxfJs(only_header) <= 2))
})

test_that("G1-41: the first project's files are unchanged by an attempt, and by a second project after a restart", {
  first <- file.path(uxfBase, "first")
  writeLines("finished", file.path(first, "results", "proteomics", "finished.tsv"))
  before <- uxfHashes(first)
  uxfDriver$run_js("document.querySelector('.sidebar-menu a[data-value=\"home\"]').click();")
  Sys.sleep(1)
  expect_match(uxfText("#home_next .omic-where"), "Project first", fixed = TRUE)
  expect_match(uxfText("#home_next .omic-path"), "first", fixed = TRUE)
  # Start Analysis stays and asks; "Go on" changes nothing.
  expect_equal(uxfShown("#start_analysis"), 1)
  uxfDriver$run_js("document.getElementById('start_analysis').click();")
  expect_true(uxfWait(function() grepl("The project first is open", uxfText("#shiny-modal"))), info = "question")
  expect_equal(uxfShown("#experiment_label"), 0)
  uxfEscape()
  expect_identical(uxfHashes(first), before)
  expect_identical(list.files(uxfBase), "first")

  # After closing and starting again (a new session): the second project has its own folder.
  start <- function(driver, label) {
    expect_true(uxfWait(function() uxfJs("!!document.getElementById('msr-announce')", driver), 90), info = "page loaded")
    driver$run_js("document.getElementById('proteomics_box').click();")
    Sys.sleep(1)
    driver$run_js("document.getElementById('start_analysis').click();")
    expect_true(uxfWait(function() uxfJs("!!document.getElementById('experiment_label')", driver)), info = "setup window")
    Sys.sleep(1)
    driver$set_inputs(experiment_label = label, project_dir = uxfBase, wait_ = FALSE)
    Sys.sleep(1)
    driver$run_js("document.getElementById('confirm_setup').click();")
  }
  second <- e2e_new_app_driver("ux-fix2-shell-second", launch_surface = "run_app")
  withr::defer(second$stop())
  start(second, "second")
  expect_true(uxfWait(function() uxfJs("!!document.getElementById('shiny-tab-proteomics_tab')", second), 120), info = "second page")
  expect_true(uxfWait(function() dir.exists(file.path(uxfBase, "second", "results", "proteomics"))), info = "second folder")
  expect_identical(uxfHashes(first), before)

  third <- e2e_new_app_driver("ux-fix2-shell-third", launch_surface = "run_app")
  withr::defer(third$stop())
  start(third, "first")
  expect_true(uxfWait(function() uxfJs("!!document.getElementById('reuse_project')", third)), info = "exists window")
  Sys.sleep(1)
  third$run_js("document.getElementById('reuse_project').click();")
  expect_true(uxfWait(function() grepl("Your earlier steps do not open by themselves.",
    uxfText("#reopen_note_proteomics", third), fixed = TRUE), 120), info = "reopen note")
})

test_that("G4-05, G3-31: the earlier project's folder fills label and folder; a folder message stands under its box", {
  driver <- e2e_new_app_driver("ux-fix2-shell-earlier", launch_surface = "run_app")
  withr::defer(driver$stop())
  expect_true(uxfWait(function() uxfJs("!!document.getElementById('msr-announce')", driver), 90), info = "page loaded")
  driver$run_js("document.getElementById('proteomics_box').click();")
  Sys.sleep(1)
  driver$run_js("document.getElementById('use_earlier_project').click();")
  expect_true(uxfWait(function() uxfJs("!!document.getElementById('browse_earlier_typed')", driver)), info = "setup window")
  Sys.sleep(1)
  driver$set_inputs(browse_earlier_typed = file.path(uxfBase, "first"), wait_ = FALSE)
  expect_true(uxfWait(function() identical(uxfJs("document.getElementById('experiment_label').value", driver), "first")),
    info = "label filled")
  expect_identical(uxfJs("document.getElementById('project_dir').value", driver), uxfBase)
  driver$set_inputs(browse_earlier_typed = "", wait_ = FALSE)
  expect_true(uxfWait(function() identical(uxfJs("document.getElementById('experiment_label').value", driver), "")),
    info = "no earlier project stays filled in")
  driver$set_inputs(browse_earlier_typed = file.path(uxfBase, "nowhere"), wait_ = FALSE)
  Sys.sleep(1)
  driver$run_js("document.getElementById('confirm_setup').click();")
  expect_true(uxfWait(function() grepl("holds no MultiScholaR project",
    uxfText("#earlier_project_problem", driver), fixed = TRUE)), info = "message under the box")
})

test_that("G1-41: a lost connection is still reported; the reload that starts another project is not", {
  driver <- e2e_new_app_driver("ux-fix2-shell-lost", launch_surface = "run_app")
  withr::defer(driver$stop())
  expect_true(uxfWait(function() uxfJs("!!document.getElementById('msr-announce')", driver), 90), info = "page loaded")
  box <- "!!document.getElementById('msr-disconnect-box')"
  driver$run_js("window.msrFreshStart = true; jQuery(document).trigger('shiny:disconnected');")
  expect_false(uxfJs(box, driver))
  driver$run_js("window.msrFreshStart = false; jQuery(document).trigger('shiny:disconnected');")
  expect_true(uxfJs(box, driver))
  e2e_assert_no_console_errors(driver)
})
