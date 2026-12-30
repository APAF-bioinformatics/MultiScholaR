# UX audit, round two, lane "shell": contrast and keyboard on the pages of each omic, in both themes (used by the
# test-ux-fix2-shell-pages-* and colours files).

uxf2Journeys <- function(file, driver, envir) {
  env <- new.env(parent = envir)
  blocks <- list()
  env$test_that <- function(desc, code) blocks[[desc]] <<- substitute(code)
  env$library <- function(...) invisible(NULL)
  env$e2e_new_app_driver <- function(...) driver
  env$e2e_stop_driver <- function(...) invisible(NULL)
  sys.source(testthat::test_path(file), envir = env)
  function(desc, tag, label = NULL) {
    env$tempdir <- function() {
      root <- file.path(base::tempdir(), tag)
      dir.create(root, showWarnings = FALSE)
      root
    }
    block <- blocks[[grep(desc, names(blocks), fixed = TRUE)]]
    if (!is.null(label)) {
      for (i in seq_along(block)) {
        line <- block[[i]]
        if (is.call(line) && identical(line[[1L]], as.name("<-")) && identical(line[[2L]], as.name("case_id"))) {
          block[[i]][[3L]] <- label
        }
      }
    }
    run <- new.env(parent = env)
    eval(block, run)
    # The project folder the journey made: some journeys are a call of one function, so it is looked for on disk.
    made <- list.dirs(list.dirs(file.path(base::tempdir(), tag), recursive = FALSE), recursive = FALSE)
    made[dir.exists(file.path(made, "results"))]
  }
}

# Every visible text with its contrast against what is really behind it (backgrounds composited, a gradient by its first
# colour, SVG text by its fill). Returns the texts under 7 to 1, one per line: ratio, needed, path, colours, text.
uxfContrast <- "
(function() {
  function rgb(s) { var m = String(s).match(/[0-9.]+/g); if (!m) return [0, 0, 0, 0]; m = m.map(Number); if (m.length < 4) m[3] = 1; return m; }
  function lum(c) {
    var v = c.slice(0, 3).map(function(x) { x /= 255; return x <= 0.03928 ? x / 12.92 : Math.pow((x + 0.055) / 1.055, 2.4); });
    return 0.2126 * v[0] + 0.7152 * v[1] + 0.0722 * v[2];
  }
  function over(a, b) { return [0, 1, 2].map(function(i) { return a[i] * a[3] + b[i] * (1 - a[3]); }).concat([1]); }
  function behind(el) {
    var st = [];
    for (; el; el = el.parentElement) {
      var s = getComputedStyle(el);
      if (s.backgroundImage !== 'none') {
        var g = s.backgroundImage.match(/rgba?\\([^)]*\\)/g);
        if (!g) return null;
        var first = rgb(g[0]);
        st.push(first);
        if (first[3] >= 1) break;
      }
      var c = rgb(s.backgroundColor);
      if (c[3] > 0) { st.push(c); if (c[3] >= 1) break; }
    }
    var r = [255, 255, 255, 1];
    for (var i = st.length - 1; i >= 0; i--) r = over(st[i], r);
    return r;
  }
  function path(el) {
    var p = [];
    for (var i = 0; el && i < 4; el = el.parentElement, i++) {
      p.unshift(el.tagName.toLowerCase() + (typeof el.className === 'string' && el.className.trim() ?
        '.' + el.className.trim().split(/\\s+/).slice(0, 3).join('.') : ''));
    }
    return p.join('>');
  }
  var out = [];
  document.querySelectorAll('body *').forEach(function(el) {
    if (el.closest('.sr-only, .msr-visually-hidden, script, style, noscript, [disabled], .disabled, .shiny-busy-indicator')) return;
    var field = el.matches('input:not([type=checkbox]):not([type=radio]):not([type=hidden]):not([type=file]), textarea, select');
    var own = field ? (el.value || '').trim() : Array.from(el.childNodes).filter(function(n) {
      return n.nodeType === 3 && n.textContent.trim(); }).map(function(n) { return n.textContent.trim(); }).join(' ');
    if (!own) return;
    if (el.checkVisibility && !el.checkVisibility({ checkOpacity: true, checkVisibilityCSS: true })) return;
    // A box of one pixel that hides what is in it is read out, not shown.
    for (var up = el.parentElement; up && up !== document.body; up = up.parentElement) {
      if (up.getBoundingClientRect().width <= 1 && getComputedStyle(up).overflow === 'hidden') return;
    }
    var r = el.getBoundingClientRect();
    if (r.width < 2 || r.height < 2 || r.bottom + window.scrollY < 0 || r.right + window.scrollX < 0) return;
    var s = getComputedStyle(el), bg = behind(el);
    if (!bg) return;
    var fg = over(rgb(el.ownerSVGElement ? s.fill : s.color), bg), a = lum(fg), b = lum(bg);
    var ratio = (Math.max(a, b) + 0.05) / (Math.min(a, b) + 0.05);
    var size = parseFloat(s.fontSize);
    var need = (size >= 24 || (size >= 18.66 && Number(s.fontWeight) >= 700)) ? 3 : 4.5;
    if (ratio < 7) out.push([ratio.toFixed(2), need, path(el), fg.slice(0, 3).map(Math.round).join(','),
      bg.slice(0, 3).map(Math.round).join(','), own.replace(/[\\s|]+/g, ' ').slice(0, 40)].join('|'));
  });
  return Array.from(new Set(out)).join('\\n');
})()"

# Log every text of one page in one theme (for the comparison with the base) and return those under what they need.
uxfScanColours <- function(driver, where, theme) {
  records <- strsplit(driver$get_js(uxfContrast), "\n", fixed = TRUE)[[1L]]
  if (!length(records)) return("")
  message(paste(sprintf("UXC|%s|%s|%s", theme, where, records), collapse = "\n"))
  bad <- records[vapply(strsplit(records, "|", fixed = TRUE), function(r) as.numeric(r[[1L]]) < as.numeric(r[[2L]]), logical(1))]
  paste(utils::head(bad, 40L), collapse = "\n")
}

# Elements a mouse can press that the keyboard cannot reach.
uxf3Unreachable <- "
(function() {
  var bad = [];
  document.querySelectorAll('.tab-pane.active [onclick], .tab-pane.active a, .tab-pane.active .btn, .tab-pane.active .action-button').forEach(function(el) {
    if (el.offsetParent === null || el.closest('.disabled, [disabled], .html-widget, .irs, .selectize-dropdown, .sr-only')) return;
    var own = el.tabIndex >= 0 && (el.tagName !== 'A' || el.hasAttribute('href') || el.hasAttribute('tabindex'));
    if (own || el.querySelector('input, button, a[href], [tabindex]')) return;
    if (el.closest('ul.nav')) return;
    bad.push(el.tagName + ' ' + el.id + ' ' + el.className + ' ' + (el.textContent || '').trim().slice(0, 40));
  });
  return Array.from(new Set(bad)).slice(0, 20).join('\\n');
})()"

uxf3Focus <- "
(function() {
  var el = document.activeElement;
  if (!el || el === document.body) return '';
  var seen = [el, el.closest('.btn-file'), el.closest('.selectize-input'), el.closest('.irs')].some(function(x) {
    if (!x) return false;
    var s = getComputedStyle(x);
    return s.outlineStyle !== 'none' && parseFloat(s.outlineWidth) >= 2;
  });
  if (seen || el.closest('.irs, .html-widget') || el.tagName === 'IFRAME') return '';
  return el.tagName + ' ' + el.id + ' ' + el.className;
})()"

# Contrast of the edges of boxes, tiles, wells and tables' panes against the page (3 to 1), and of what is typed into a
# drop-down and written in a progress message (4.5 to 1); the live regions and the page's landmarks.
uxf3Measures <- "
(function() {
  function rgb(s) { var m = s.match(/[0-9.]+/g); return m ? m.map(Number) : [0, 0, 0, 0]; }
  function lum(c) {
    var v = c.slice(0, 3).map(function(x) { x /= 255; return x <= 0.03928 ? x / 12.92 : Math.pow((x + 0.055) / 1.055, 2.4); });
    return 0.2126 * v[0] + 0.7152 * v[1] + 0.0722 * v[2];
  }
  function ratio(a, b) { a = lum(a); b = lum(b); return (Math.max(a, b) + 0.05) / (Math.min(a, b) + 0.05); }
  function behind(el) {
    for (; el; el = el.parentElement) { var c = rgb(getComputedStyle(el).backgroundColor); if (c.length < 4 || c[3] > 0.5) return c; }
    return [255, 255, 255];
  }
  var out = [], worst = {};
  function note(what, value) { if (!(what in worst) || value < worst[what]) worst[what] = value; }
  document.querySelectorAll('.tab-pane.active .box, .tab-pane.active .well, .tab-pane.active .panel').forEach(function(el) {
    if (el.offsetParent === null) return;
    var s = getComputedStyle(el);
    var edge = parseFloat(s.borderLeftWidth) > 0 ? rgb(s.borderLeftColor) : (parseFloat(s.borderTopWidth) > 0 ? rgb(s.borderTopColor) : null);
    var kind = el.classList.contains('box') ? 'box edge' : el.classList.contains('well') ? 'well edge' : 'panel edge';
    if (edge) note(kind, ratio(edge, behind(el.parentElement))); else note(kind + ' missing', 1);
  });
  var input = Array.from(document.querySelectorAll('.tab-pane.active .selectize-input input')).find(function(e) { return e.offsetParent !== null; });
  if (input) note('typed into a drop-down', ratio(rgb(getComputedStyle(input).color), behind(input)));
  var box = document.createElement('div');
  box.innerHTML = '<div class=\\'shiny-progress-notification\\'><div class=\\'shiny-notification\\'><div class=\\'shiny-notification-content\\'><div class=\\'shiny-progress\\'><div class=\\'progress-text\\'><span class=\\'progress-message\\'>Working</span> <span class=\\'progress-detail\\'>detail</span></div></div></div></div></div>';
  document.body.appendChild(box);
  box.querySelectorAll('.progress-message, .progress-detail').forEach(function(e) { note('progress text', ratio(rgb(getComputedStyle(e).color), behind(e))); });
  box.remove();
  Object.keys(worst).forEach(function(k) { out.push(k + ' ' + worst[k].toFixed(2)); });
  return out.join('; ');
})()"

uxf3Landmarks <- "
(function() {
  var pane = document.querySelector('.tab-pane.active');
  var live = pane ? pane.closest('[aria-live]') : null;
  return [document.documentElement.lang, document.querySelectorAll('[role=main], main').length,
    Array.from(document.querySelectorAll('[role=heading][aria-level=\\'1\\'], h1')).filter(function(e) { return e.offsetParent !== null; }).length,
    live ? live.getAttribute('aria-live') : 'none',
    Array.from(document.querySelectorAll('img')).filter(function(e) { return e.offsetParent !== null && !e.hasAttribute('alt') && !e.closest('.shiny-plot-output, .html-widget, .shiny-image-output'); }).length
  ].join(' ');
})()"

# On the lane's base the omics' pages are tab panes outside any tab container (G2-04), so a page is not shown until the
# pane and the panes around it are marked as open. On the repaired code this changes nothing.
uxfShow <- function(driver, omic) {
  driver$run_js(sprintf(paste0("document.querySelectorAll('#shiny-tab-%s_tab').forEach(function(p) { for (var e = p; e; ",
    "e = e.parentElement) if (e.classList.contains('tab-pane')) e.classList.add('active'); });"), omic))
}

uxf3Scan <- function(driver, omic) {
  js <- function(code) driver$get_js(code)
  tab <- function() {
    input <- driver$get_chromote_session()$Input
    input$dispatchKeyEvent(type = "rawKeyDown", key = "Tab", code = "Tab", windowsVirtualKeyCode = 9L)
    input$dispatchKeyEvent(type = "keyUp", key = "Tab", code = "Tab", windowsVirtualKeyCode = 9L)
    Sys.sleep(0.1)
  }
  links <- sprintf("#shiny-tab-%s_tab a[data-toggle=tab], #shiny-tab-%s_tab a[data-toggle=pill]", omic, omic)
  driver$run_js(sprintf("document.querySelector('.sidebar-menu a[data-value=\"%s_tab\"]').click();", omic))
  Sys.sleep(2)
  uxfShow(driver, omic)
  findings <- new.env(parent = emptyenv())
  findings$pages <- 0L
  add <- function(kind, where, text) {
    message("UXF3 ", kind, " | ", omic, " | ", where, " | ", gsub("\\n", " // ", text))
  }
  problems <- character()
  note <- function(kind, where, text) {
    if (nzchar(text)) {
      problems <<- c(problems, paste(kind, where, text))
      add(kind, where, text)
    }
  }
  measure <- function(where, walk) {
    findings$pages <- findings$pages + 1L
    for (dark in c(TRUE, FALSE)) {
      theme <- if (dark) "dark" else "light"
      driver$run_js(sprintf("if (document.body.classList.contains('dark-mode') !== %s) toggleDarkMode();", tolower(dark)))
      Sys.sleep(0.7)
      note(paste("contrast", theme), where, uxfScanColours(driver, paste(omic, where), theme))
      add(paste("measures", theme), where, js(uxf3Measures))
      if (walk) {
        driver$run_js("document.activeElement.blur(); window.scrollTo(0, 0);")
        missing <- character()
        for (i in seq_len(45L)) {
          tab()
          missing <- c(missing, js(uxf3Focus))
        }
        note(paste("no focus ring", theme), where, paste(unique(missing[nzchar(missing)]), collapse = "\\n"))
      }
    }
    note("not reachable by keyboard", where, js(uxf3Unreachable))
    add("landmarks (lang main h1 live images-without-alt)", where, js(uxf3Landmarks))
  }
  seen <- character()
  repeat {
    names <- unlist(js(sprintf(paste0("Array.from(document.querySelectorAll('%s')).filter(function(a) { return a.offsetParent !== null; })",
      ".map(function(a) { return (a.closest('ul').id || '') + '>' + a.getAttribute('data-value'); })"), links)))
    left <- setdiff(names, seen)
    if (!length(left)) break
    name <- left[[1L]]
    seen <- c(seen, name)
    driver$run_js(sprintf(paste0("Array.from(document.querySelectorAll('%s')).find(function(a) { return (a.closest('ul').id || '') + '>' ",
      "+ a.getAttribute('data-value') === %s; }).click();"), links, jsonlite::toJSON(name, auto_unbox = TRUE)))
    Sys.sleep(3)
    measure(name, walk = length(seen) %% 2L == 1L)
    if (length(seen) > 40L) break
  }
  message("UXF3 pages measured | ", omic, " | ", findings$pages, " | ", paste(seen, collapse = ", "))
  list(pages = findings$pages, problems = problems)
}

