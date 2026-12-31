library(testthat)
test_that("measure", {
    skip_if_no_e2e_browser()
    out <- normalizePath(testthat::test_path("..", "..", "audit-steprow"), mustWork = TRUE)
    say <- function(file, ...) cat(paste(..., sep = "\t"), "\n", sep = "", file = file.path(out, file), append = TRUE)
    app <- tempfile("app-"); dir.create(app)
    writeLines(c("library(MultiScholaR)", "MultiScholaR::run_app(test_mode = TRUE)"), file.path(app, "app.R"))
    driver <- shinytest2::AppDriver$new(app, width = 1366L, height = 768L, timeout = 60000L, load_timeout = 180000L)
    on.exit(driver$stop(), add = TRUE)
    js <- function(code) driver$get_js(code)
    set <- function(w, h = 768L) for (k in 1:5) { said <- tryCatch({ driver$set_window_size(w, h, wait = FALSE); NULL }, error = conditionMessage)
        if (is.null(said)) return(invisible()); say("tabs.txt", "width tried again", w, said); Sys.sleep(20) }
    size <- function(w, h = 768L) { set(w, h); Sys.sleep(1) }
    shot <- function(name) tryCatch(driver$get_screenshot(file.path(out, paste0(name, ".png")), selector = "viewport"), error = function(e) say("tabs.txt", name, conditionMessage(e)))
    root <- tempfile("p-"); dir.create(root)
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(driver, c("proteomics", "metabolomics", "lipidomics", "transcriptomics"), timeout = 60000L)
    e2e_complete_project_setup(driver, "audit-steprow", root, timeout = 60000L)
    Sys.sleep(15)
    tabs <- unlist(js("Array.from(document.querySelectorAll('.sidebar-menu a[data-value]')).map(function(a) { return a.getAttribute('data-value'); })"))
    say("tabs.txt", paste(tabs, collapse = " "))
    row <- function(word) js(sprintf(r"---((function(word) {
      var ul = Array.from(document.querySelectorAll('ul.omic-steps')).filter(function(u) { return u.offsetParent !== null; })[0];
      if (!ul) return 'no list';
      var lis = Array.from(ul.children).filter(function(x) { return x.tagName === 'LI'; });
      var was = lis.map(function(l) { return l.querySelector('.omic-step-word').textContent; });
      if (word) lis.forEach(function(l) { l.querySelector('.omic-step-word').textContent = word; });
      var rows = {}, cut = [], split = [];
      lis.forEach(function(l) { rows[l.offsetTop] = (rows[l.offsetTop] || 0) + 1; var a = l.querySelector('a');
        var box = a.getBoundingClientRect(); var w = document.createTreeWalker(a, NodeFilter.SHOW_TEXT), t;
        while ((t = w.nextNode())) { var m, re = /\S+/g; while ((m = re.exec(t.data))) { var r = document.createRange();
          r.setStart(t, m.index); r.setEnd(t, m.index + m[0].length); var q = r.getClientRects();
          if (q.length > 1 && q[q.length-1].top > q[0].top + 4) split.push(m[0]);
          if (r.getBoundingClientRect().right > box.right + 0.5) cut.push(m[0]); } } });
      var o = Object.keys(rows).map(Number).sort(function(a,b){return a-b;}).map(function(k){return rows[k];}).join('+');
      var widths = lis.map(function(l) { return Math.round(l.getBoundingClientRect().width); }).join(',');
      var res = [ul.clientWidth, o, 'height ' + ul.offsetHeight, 'widths ' + widths, 'cut ' + (cut.join(' ') || '-'), 'split ' + (split.join(' ') || '-'),
        'sideways ' + (document.documentElement.scrollWidth - document.documentElement.clientWidth)].join('\t');
      lis.forEach(function(l, i) { l.querySelector('.omic-step-word').textContent = was[i]; });
      return res; })(%s))---", if (nzchar(word)) deparse(word) else "null"))
    words <- c("", "Done", "Do this now", "Not ready yet", "Optional", "Out of date", "Not done", "Skipped", "Needed to finish", "Not recorded")
    widths <- as.integer(c(1366, 1280, 1200, 1150, 1100, 1060, 1040, 1024, 1020, 1015, 1010, 1005, 1001, 1000, 990, 975, 960, 945, 930, 915, 901, 900,
        880, 860, 840, 820, 800, 780, 768, 767, 720, 683, 640, 600, 560, 540, 520, 512, 500, 480, 460, 440, 427, 400, 375, 360, 340, 320))
    # The top bar: at rest, and what it does during a change of width and during a picture.
    sample <- "window.barLog = []; window.barFrom = performance.now(); window.barOn = true; (function f() { var h = document.querySelector('.main-header'), l = h.querySelector('.logo'), n = h.querySelector('.navbar'); var s = [innerWidth, document.documentElement.clientWidth, h.offsetHeight, Math.round(l.getBoundingClientRect().width), Math.round(parseFloat(getComputedStyle(n).marginLeft))].join('/'); var b = window.barLog; if (!b.length || b[b.length-1].split(' ')[1] !== s) b.push(Math.round(performance.now() - window.barFrom) + ' ' + s); if (window.barOn) requestAnimationFrame(f); })()"
    driver$run_js("document.documentElement.style.overflowY = ''")
    for (w in c(1366L, 1280L, 1024L, 800L, 768L, 767L, 640L, 1366L)) { size(w); Sys.sleep(3)
        say("bar-rest.tsv", w, js("(function() { var h = document.querySelector('.main-header'); return [h.offsetHeight, h.querySelector('.logo').offsetWidth, getComputedStyle(h.querySelector('.navbar')).marginLeft, document.body.className].join(' | '); })()")) }
    watched <- function(what, code) { driver$run_js(sample); Sys.sleep(0.5); code(); Sys.sleep(3); driver$run_js("window.barOn = false"); say("bar-moves.txt", what, js("window.barLog.join('\\n    ')")); Sys.sleep(1) }
    watched("1366 to 1024", function() set(1024L, 768L))
    watched("1024 to 640", function() set(640L, 768L))
    watched("640 to 1366", function() set(1366L, 768L))
    watched("picture at 1366", function() shot("bar-1366"))
    watched("picture at 1366 again", function() shot("bar-1366-b"))
    # the same slide made slow, so that the picture is taken inside it if there is one
    driver$run_js("var s = document.createElement('style'); s.id = 'slow'; s.textContent = '.main-header .logo { transition: width 20s linear !important; } .main-header .navbar { transition: margin-left 20s linear !important; }'; document.head.appendChild(s)")
    watched("picture at 1366 with a 20 s slide", function() shot("bar-slow"))
    Sys.sleep(22); driver$run_js("document.getElementById('slow').textContent = '.main-header .logo, .main-header .navbar { transition: none !important; }'")
    watched("picture at 1366 with no slide", function() shot("bar-none"))
    driver$run_js("document.getElementById('slow').remove()")
    watched("menu button", function() driver$run_js("document.querySelector('.sidebar-toggle').click()"))
    watched("menu button back", function() driver$run_js("document.querySelector('.sidebar-toggle').click()"))
    # The factor summary, in its own place on the real Results page.
    size(1366L)
    driver$run_js("$(\".sidebar-menu a[data-value='integration_tab']\").tab('show')"); Sys.sleep(2)
    driver$run_js("$(\"ul[id$='integration_tabs'] a[data-value='results']\").tab('show')"); Sys.sleep(8)
    base <- c("lipidomics_LCMS_Pos", "lipidomics_LCMS_Neg", "metabolomics_LCMS_Pos", "metabolomics_GCMS", "proteomics", "transcriptomics",
        "metabolomics_LCMS_Neg", "lipidomics_GCMS", "metabolomics_HILIC_Pos", "metabolomics_HILIC_Neg", "lipidomics_HILIC_Pos", "lipidomics_HILIC_Neg")
    long <- sprintf("metabolomics_Untargeted_HILIC_positive_ionisation_plate%d", 1:6)
    sets <- list(two = base[1:2], six = base[1:6], eight = base[1:8], ten = base[1:10], twelve = base, longsix = long)
    for (s in names(sets)) {
        heads <- c("Factor", "Variation between groups (%)", "Adjusted p-value", sprintf("Explained in %s (%%)", sets[[s]]))
        cells <- function(f) paste0("<tr>", paste0("<td>", c(f, "99.2", "3.45e-05", rep("14.27", length(sets[[s]]))), "</td>", collapse = ""), "</tr>")
        html <- paste0("<table class='table shiny-table table- spacing-s' style='width:auto;'><thead><tr>", paste0("<th style='text-align: left;'>", heads, "</th>", collapse = ""),
            "</tr></thead><tbody>", cells("Factor1"), cells("Factor2"), "</tbody></table>")
        driver$run_js(sprintf("(function() { var d = document.querySelector('[data-testid=integration-results-summary-table]'); d.innerHTML = %s; var p = d; while (p && !p.classList.contains('tab-pane')) { p.classList.remove('shinyjs-hide', 'recalculating'); if (getComputedStyle(p).display === 'none') p.style.setProperty('display', 'block', 'important'); p = p.parentElement; } })()",
            jsonlite::toJSON(html, auto_unbox = TRUE)))
        for (w in c(1366L, 1280L, 1024L, 800L, 640L, 512L)) {
            size(w)
            say("summary.tsv", s, w, js(r"---((function() { var t = document.querySelector('[data-testid=integration-results-summary-table] table'), r = t.closest('[role=region]');
              var lines = [], split = [], broken = [];
              t.querySelectorAll('th').forEach(function(th) { var n = th.firstChild, m, re = /\S+/g, tops = {}; while ((m = re.exec(n.data))) {
                var g = document.createRange(); g.setStart(n, m.index); g.setEnd(n, m.index + m[0].length); var q = Array.from(g.getClientRects());
                q.forEach(function(x) { tops[Math.round(x.top)] = 1; }); if (q.length > 1) split.push(m[0] + ' in ' + q.length); } lines.push(Object.keys(tops).length); });
              t.querySelectorAll('td').forEach(function(c) { var g = document.createRange(); g.selectNodeContents(c); if (g.getClientRects().length > 1) broken.push(c.textContent); });
              return ['region ' + r.clientWidth, 'too wide by ' + (r.scrollWidth - r.clientWidth), 'columns ' + Array.from(t.querySelectorAll('th')).map(function(x) { return Math.round(x.offsetWidth); }).join(','),
                'lines ' + lines.join(','), 'split ' + (split.join(' | ') || '-'), 'cells broken ' + (broken.join(' ') || '-')].join('\t'); })())---"))
            if (w %in% c(1366L, 1024L)) { driver$run_js("document.querySelector('[data-testid=integration-results-summary-table]').scrollIntoView({block: 'center'})"); shot(paste0("summary-", s, "-", w)) }
        }
        driver$run_js("window.scrollTo(0, 0)")
    }
    # keep the scroll bar on, as a long page has it
    driver$run_js("document.documentElement.style.overflowY = 'scroll'")
    for (tab in c("lipidomics_tab", "transcriptomics_tab", "proteomics_tab", "integration_tab")) {
        size(1366L); at <- if (tab == 'proteomics_tab') 999:1012 else if (tab == 'integration_tab') 896:906 else widths
        driver$run_js(sprintf("$(\".sidebar-menu a[data-value='%s']\").tab('show')", tab)); Sys.sleep(6)
        for (w in at) { size(w); for (word in words[c(1, 3, 9)]) say("rows.tsv", tab, w, js("window.innerWidth"), if (nzchar(word)) word else "as drawn", row(word)) }
        for (w in c(1024L, 960L, 800L, 640L, 512L)) { size(w); Sys.sleep(1); shot(paste0("row-", tab, "-", w)) }
        size(1024L); driver$run_js("document.body.classList.add('dark-mode')"); Sys.sleep(1)
        for (word in words) say("rows-dark.tsv", tab, 1024L, word, row(word)); shot(paste0("row-", tab, "-1024-dark"))
        driver$run_js("document.body.classList.remove('dark-mode')")
    }
    expect_true(TRUE)
})
