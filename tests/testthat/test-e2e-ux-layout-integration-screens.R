# Screenshots at 1366 x 768, both themes, of the states of the Integration pages in the real app, for the owner to
# look at. Runs only when MULTISCHOLAR_INT_SCREENS_DIR names a folder. Synthetic data; a stand-in replaces MOFA2 and
# returns the stored reference factors and weights.
library(testthat)

intScreensApp <- function() {
    app <- tempfile("intapp-")
    dir.create(app)
    reference <- normalizePath(testthat::test_path("..", "testdata", "integration", "mofa_reference"), mustWork = TRUE)
    writeLines(c(
        "library(MultiScholaR)",
        sprintf("reference <- %s", deparse(reference)),
        "stored <- function(name) utils::read.delim(file.path(reference, paste0(name, '.tsv')), stringsAsFactors = FALSE)",
        "trainer <- function(views, options) {",
        "    factors <- stored('factors'); f <- as.matrix(factors[-1L]); rownames(f) <- factors$biological_sample",
        "    f <- f[colnames(views[[1L]]), , drop = FALSE]; w <- stored('weights')",
        "    weights <- lapply(stats::setNames(names(views), names(views)), function(view) {",
        "        rows <- w[w$view == view, , drop = FALSE]; m <- as.matrix(rows[-(1:2)])",
        "        rownames(m) <- paste(view, rows$feature_id, sep = ':'); m[rownames(views[[view]]), , drop = FALSE] })",
        "    v <- stored('variance_explained')",
        "    r2 <- matrix(v$r2_percent, nrow = length(unique(v$factor)), dimnames = list(unique(v$factor), unique(v$view)))",
        "    r2 <- r2[, names(views), drop = FALSE]",
        "    list(factors = f, weights = weights, r2_per_factor = r2, r2_total = colSums(r2), elbo = c(-2, -1),",
        "        iterations = 186L, options = options, versions = list(MOFA2 = 'stored reference'), messages = character(),",
        "        model_file = list(bytes = as.raw(1:3), sha256 = strrep('d', 64L), size = 3))",
        "}",
        "utils::assignInNamespace('integrationTrainMofa', trainer, 'MultiScholaR')",
        "utils::assignInNamespace('integrationMofaCapability', function(...) list(available = TRUE, reason = NA_character_),",
        "    'MultiScholaR')",
        "MultiScholaR::run_app(test_mode = TRUE)"), file.path(app, "app.R"))
    app
}

test_that("Integration pages: each state", {
    out <- Sys.getenv("MULTISCHOLAR_INT_SCREENS_DIR")
    skip_if(!nzchar(out), "MULTISCHOLAR_INT_SCREENS_DIR is not set")
    skip_if_no_e2e_browser()
    corpus <- normalizePath(testthat::test_path("..", "testdata", "integration", "corpus"), mustWork = TRUE)
    driver <- shinytest2::AppDriver$new(intScreensApp(), width = 1366L, height = 768L, timeout = 30000L,
        load_timeout = 180000L)
    on.exit({
        cat(utils::tail(utils::capture.output(print(driver$get_logs())), 80L), sep = "\n")
        driver$stop()
    }, add = TRUE)
    note <- function(name, text) cat("SCREENS ", name, ": ", paste(text, collapse = " "), "\n", sep = "",
        file = file.path(out, "checks.txt"), append = TRUE)
    js <- function(code) driver$get_js(code)
    idle <- function() Sys.sleep(10)
    # MULTISCHOLAR_INT_SCREENS_FROM = "int-07": the journey runs whole, pictures are taken from that state on (one run
    # on the runner is too slow for all of them). MULTISCHOLAR_INT_SCREENS_TO = "int-06": and up to that state.
    from <- Sys.getenv("MULTISCHOLAR_INT_SCREENS_FROM", "int-01")
    to <- Sys.getenv("MULTISCHOLAR_INT_SCREENS_TO", "int-99")
    wanted <- function(name) substr(name, 1L, 6L) >= from && substr(name, 1L, 6L) <= to
    # the browser now and then does not answer a change of width at once
    resize <- function(width, height) {
        for (attempt in 1:3) {
            said <- tryCatch({
                driver$set_window_size(width, height, wait = FALSE)
                NULL
            }, error = conditionMessage)
            if (is.null(said)) return(invisible(NULL))
            note("width", paste(width, "attempt", attempt, said))
            Sys.sleep(30)
        }
        stop("The width could not be set: ", width)
    }
    # The page has finished drawing: the server is idle, the fonts are there and two frames have been painted.
    drawn <- function() {
        driver$run_js("window.msrDrawn = false; document.fonts.ready.then(function() { requestAnimationFrame(function() { requestAnimationFrame(function() { window.msrDrawn = true; }); }); })")
        driver$wait_for_js("window.msrDrawn && !document.documentElement.classList.contains('shiny-busy')",
            timeout = 60000L)
    }
    # A screen's picture is taken from the browser itself, which waits long enough for it (shinytest2's way often left no
    # file and cost up to a minute each time); the whole page's by shinytest2 first. The seconds each capture took and what the page holds go to the notes.
    picture <- function(file, selector) {
        path <- file.path(out, file)
        for (attempt in 1:3) {
            drawn()
            started <- Sys.time()
            said <- tryCatch({
                if (attempt == 1L && identical(selector, "scrollable_area")) {
                    driver$get_screenshot(path, selector = selector)
                } else {
                    data <- driver$get_chromote_session()$Page$captureScreenshot(format = "png",
                        captureBeyondViewport = identical(selector, "scrollable_area"), timeout_ = 90)$data
                    writeBin(jsonlite::base64_dec(data), path)
                }
                NULL
            }, error = conditionMessage)
            seconds <- round(as.numeric(difftime(Sys.time(), started, units = "secs")), 1)
            note("picture", paste(file, "attempt", attempt, "seconds", seconds, "elements",
                js("document.getElementsByTagName('*').length"), "animations", js("document.getAnimations().length"),
                paste(said, collapse = " ")))
            if (is.null(said) && file.exists(path)) return(invisible(path))
        }
        stop("No picture file: ", file)
    }
    # A table wider than the box that holds it is cut at the box's edge until someone scrolls it, which "off the page"
    # does not see: every one is noted, and the factor summary must be whole.
    tables_whole <- function(name, width) {
        # after a change of width the tables keep their old width for a while: wait until the window has the new one and
        # their widths have stopped changing
        sizes <- paste0("window.innerWidth + ':' + Array.from(document.querySelectorAll(",
            "'.integration-page .tab-pane.active table')).map(function(t) { return t.offsetWidth + '/' + ",
            "t.parentElement.clientWidth; }).join()")
        last <- ""
        for (step in seq_len(20L)) {
            drawn()
            now <- js(sizes)
            if (identical(now, last) && startsWith(now, paste0(width, ":"))) break
            last <- now
            Sys.sleep(2)
        }
        note(paste(name, width, "table widths"), paste(now, "after", step, "looks"))
        cut <- as.character(unlist(js(paste0("(function() { var pane = document.querySelector('.integration-page .tab-pane.active'); ",
            "if (!pane) return []; return Array.from(pane.querySelectorAll('table')).filter(function(t) { ",
            "if (!t.offsetParent) return false; var p = t.parentElement; while (p && p !== pane) { ",
            "if (getComputedStyle(p).overflowX !== 'visible' && t.offsetWidth > p.clientWidth + 1) return true; ",
            "p = p.parentElement; } return false; }).map(function(t) { var d = t.closest('[data-testid]'); ",
            "return (d ? d.getAttribute('data-testid') : 'table') + ' ' + t.offsetWidth; }); })()"))))
        note(paste(name, width, "tables cut"), if (length(cut)) paste(cut, collapse = ", ") else "none")
        # both summary tables: the factor summary and "All factors in one table"
        expect_false(any(grepl("integration-results-summary", cut, fixed = TRUE)), info = paste(name, width))
        # from 1200 px up no word of a summary table's heading is split: a data set's name breaks after its underscores
        if (width >= 1200L) expect_identical(as.character(js(paste0("(function() { var cut = []; ",
            "document.querySelectorAll('.integration-page .tab-pane.active [data-testid^=integration-results-summary] th')",
            ".forEach(function(c) { if (!c.offsetParent) return; Array.from(c.childNodes).flatMap(function(n) { return n.nodeType === 3 ? [n] : Array.from(n.childNodes); }).forEach(function(t) { ",
            "if (t.nodeType !== 3) return; var m, w = /[^ _]+_?/g; while ((m = w.exec(t.data))) { ",
            "var r = document.createRange(); r.setStart(t, m.index); r.setEnd(t, m.index + m[0].length); ",
            "if (new Set(Array.from(r.getClientRects()).map(function(b) { return Math.round(b.top); })).size > 1) ",
            "cut.push(m[0]); } }); }); return cut.join(); })()"))), "", info = paste(name, width))
        # a table of factor values wider than its box scrolls there: its box shows a scroll bar, it does not hide
        hidden <- js(paste0("Array.from(document.querySelectorAll('.integration-page .tab-pane.active ",
            "[data-testid=integration-results-factor-values] .dataTables_scrollBody')).filter(function(b) { ",
            "return b.offsetParent && b.scrollWidth > b.clientWidth + 1 && ",
            "['auto', 'scroll'].indexOf(getComputedStyle(b).overflowX) < 0; }).length"))
        expect_equal(hidden, 0, label = paste(name, width, "factor values without a scroll bar"))
    }
    shoot <- function(name) {
        if (!wanted(name)) return(invisible(NULL))
        note("shooting", paste(name, format(Sys.time(), "%H:%M:%S")))
        idle()
        # the top bar's slide after a change of size is caught half way by a slow runner: no slide in the pictures
        driver$run_js(paste0("if (!window.msrStill) { window.msrStill = document.createElement('style'); ",
            "window.msrStill.textContent = '.main-header .logo, .main-header .navbar { transition: none !important; }'; ",
            "document.head.appendChild(window.msrStill); }"))
        bar <- js("(function() { var h = document.querySelector('.main-header'); return h ? h.offsetHeight : 0; })()")
        note(name, paste("top bar height", bar))
        expect_lte(bar, 60, label = paste(name, "top bar height"))
        tables_whole(name, 1366L)
        driver$run_js("window.scrollTo(0, 0)")
        for (theme in c("light", "dark")) {
            driver$run_js(sprintf("document.body.classList.toggle('dark-mode', %s)", tolower(theme == "dark")))
            Sys.sleep(1)
            picture(paste0(name, "-", theme, ".png"), "viewport")
            note(paste(name, theme, "contrast"), js(r"---((function() { function rgb(c) { var m = c.match(/[\d.]+/g).map(Number); return m.length < 4 ? m.concat(1) : m; } function lum(c) { return [0,1,2].map(function(i) { var v = c[i]/255; return v <= 0.03928 ? v/12.92 : Math.pow((v+0.055)/1.055, 2.4); }).reduce(function(a,v,i) { return a + v*[0.2126,0.7152,0.0722][i]; }, 0); } function over(a,b) { return [0,1,2].map(function(i) { return a[i]*a[3] + b[i]*(1-a[3]); }).concat(1); } function bg(e) { var s = []; while (e) { var c = rgb(getComputedStyle(e).backgroundColor); if (c[3] > 0) s.push(c); if (c[3] === 1) break; e = e.parentElement; } var r = [255,255,255,1]; s.reverse().forEach(function(c) { r = over(c, r); }); return r; } var page = document.querySelector('.integration-page'); if (!page) return 'no page'; var n = 0, bad = {}; page.querySelectorAll('*').forEach(function(e) { if (!e.offsetParent || e.closest('svg')) return; var t = Array.from(e.childNodes).filter(function(x) { return x.nodeType === 3 && x.textContent.trim(); }).map(function(x) { return x.textContent.trim(); }).join(' '); if (!t) return; var b = bg(e), f = over(rgb(getComputedStyle(e).color), b), l = [lum(f), lum(b)].sort(function(x,y) { return y-x; }), k = (l[0]+0.05)/(l[1]+0.05); n++; if (k < 4.5) bad[k.toFixed(2) + (e.closest('[disabled]') ? ' off' : '') + ' ' + e.tagName + '.' + e.className + ' "' + t.slice(0,50) + '"'] = 1; }); var fill = Array.from(page.querySelectorAll('.btn, button')).filter(function(e) { return e.offsetParent && !e.disabled && rgb(getComputedStyle(e).backgroundColor).slice(0,3).join() !== rgb(getComputedStyle(page).color).slice(0,3).join(); }).map(function(e) { return e.innerText.trim().slice(0,40) + '=' + getComputedStyle(e).backgroundColor; }); return n + ' texts; under 4.5: ' + (Object.keys(bad).slice(0,15).join(' | ') || 'none') + '; buttons: ' + fill.join(' | '); })())---"))
        }
        picture(paste0(name, "-whole-dark.png"), "scrollable_area")
        driver$run_js("document.body.classList.remove('dark-mode')")
        note(name, js(paste0("(function() { var p = document.querySelector('.integration-page'); if (!p) return 'no page'; ",
            "var b = p.querySelector('.tab-pane.active .omic-bar .omic-main .btn'); var r = b && b.getBoundingClientRect(); ",
            "var n = p.querySelector('.omic-next, [data-testid=omic-next-line]'); ",
            "return 'main button ' + (r ? Math.round(r.top) + ' to ' + Math.round(r.bottom) + (b.disabled ? ' off' : ' on') : 'none') + ",
            "'; scroll width ' + document.documentElement.scrollWidth + ' of ' + window.innerWidth + ",
            "'; next: ' + (n ? n.innerText.replace(/\\s+/g, ' ') : ''); })()")))
    }
    tab <- function(value) {
        driver$run_js(sprintf("$(\"ul[id$='integration_tabs'] a[data-value='%s']\").tab('show')", value))
        idle()
    }
    press <- function(testid) {
        driver$run_js(sprintf("document.querySelector('[data-testid=\"%s\"]').click()", testid))
        idle()
    }
    # The Model page after training: the training line is gone and the bar says how it ended.
    trained <- function() {
        driver$wait_for_js(paste0("(function() { var p = document.querySelector('.integration-page .tab-pane.active'); ",
            "var s = p && p.querySelector('.omic-status'); return !!s && !document.querySelector('.integration-training-line') && ",
            "!document.documentElement.classList.contains('shiny-busy') && /Done|Look at this/.test(s.innerText); })()"),
            timeout = 900000L)
    }
    # 1280 px wide, and 200 % zoom of it (640 CSS px): no sideways scroll, the bar's button on the page.
    widths <- function(name) {
        if (!wanted(name)) return(invisible(NULL))
        for (size in list(c(1280L, 720L), c(1024L, 768L), c(640L, 360L))) {
            resize(size[[1L]], size[[2L]])
            Sys.sleep(3)
            note(paste(name, "width", size[[1L]]), js(paste0("(function() { var pane = document.querySelector('.integration-page .tab-pane.active'); ",
                "if (!pane) return 'no page'; var wide = window.innerWidth; var out = Array.from(pane.querySelectorAll('.btn, .form-control, table, img')).filter(",
                "function(x) { var r = x.getBoundingClientRect(); var p = x.closest('[style*=overflow], .dataTables_scrollBody, .table-responsive, .shiny-html-output'); ",
                "return r.width > 0 && r.right > wide + 1 && !(p && p.scrollWidth > p.clientWidth); }).map(function(x) { return x.tagName + '#' + x.id; }); ",
                "return 'scroll width ' + document.documentElement.scrollWidth + ' of ' + wide + '; off the page: ' + (out.join(' ') || 'nothing'); })()")))
            if (size[[1L]] >= 1024L) tables_whole(name, size[[1L]])
            picture(paste0(name, "-", size[[1L]], ".png"), "viewport")
            lower <- "document.querySelector('.integration-page .tab-pane.active [data-testid=integration-results-summary] table')"
            if (size[[1L]] >= 1024L && isTRUE(js(paste0("!!", lower)))) {
                driver$run_js(paste0(lower, ".scrollIntoView({block: 'center'})"))
                picture(paste0(name, "-", size[[1L]], "-all-factors.png"), "viewport")
                driver$run_js("window.scrollTo(0, 0)")
            }
            driver$run_js("document.body.classList.add('dark-mode')")
            Sys.sleep(1)
            picture(paste0(name, "-", size[[1L]], "-dark.png"), "viewport")
            driver$run_js("document.body.classList.remove('dark-mode')")
        }
        resize(1366L, 768L)
        Sys.sleep(2)
    }
    # The keyboard: Tab from the open tab's name reaches the bar's main button; Enter on it is the press.
    key <- function(name, code, number, text = NULL) {
        session <- driver$get_chromote_session()
        session$Input$dispatchKeyEvent(type = "keyDown", key = name, code = code, windowsVirtualKeyCode = number,
            text = text %||% "")
        session$Input$dispatchKeyEvent(type = "keyUp", key = name, code = code, windowsVirtualKeyCode = number)
    }
    keyboard_press <- function(testid) {
        driver$run_js("$(\"ul[id$='integration_tabs'] li.active a\").focus()")
        for (step in seq_len(60L)) {
            key("Tab", "Tab", 9L)
            if (isTRUE(js(sprintf("document.activeElement.getAttribute('data-testid') === '%s'", testid)))) break
        }
        reached <- isTRUE(js(sprintf("document.activeElement.getAttribute('data-testid') === '%s'", testid)))
        note("keyboard", paste(testid, if (reached) paste("reached after", step, "Tab presses; Enter pressed") else "NOT reached"))
        expect_true(reached, info = testid)
        if (reached) key("Enter", "Enter", 13L, "\r")
        idle()
    }
    tryShoot <- function(code) tryCatch(code, error = function(error) note("stopped", conditionMessage(error)))

    case_id <- "ux-layout-screens-integration"
    root <- tempfile("screens-")
    dir.create(root)
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(driver, c("proteomics", "metabolomics", "lipidomics", "transcriptomics"), timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
    Sys.sleep(10)
    driver$run_js("$(\"a[data-value='integration_tab']\").tab('show')")
    idle()
    shoot("int-01-import-nothing-saved")
    for (value in c("alignment", "model", "results", "enrichment", "record")) {
        tab(value)
        shoot(paste0("int-02-", value, "-not-ready"))
    }
    folders <- list.dirs(root)
    integration <- folders[basename(folders) == "integration" & !grepl("/(results|scripts)/", folders)]
    note("folder", integration)
    # the folder the Import page searches: <experiment>/integration
    target <- integration[basename(dirname(integration)) == case_id][[1L]]
    for (omic in list.dirs(corpus, recursive = FALSE)) {
        dir.create(file.path(target, basename(omic)), showWarnings = FALSE, recursive = TRUE)
        file.copy(list.files(omic, full.names = TRUE), file.path(target, basename(omic)), overwrite = TRUE)
    }
    tab("import")
    press("integration-import-rescan")
    shoot("int-03-import-ready")
    widths("int-03-import-ready")
    keyboard_press("integration-import-commit")
    shoot("int-04-import-done")
    tab("alignment")
    shoot("int-05-alignment-ready")
    widths("int-05-alignment-ready")
    keyboard_press("integration-alignment-confirm")
    shoot("int-06-alignment-done")
    tab("model")
    shoot("int-07-model-ready")
    widths("int-07-model-ready")
    press("integration-model-run")
    trained()
    shoot("int-08-model-done")
    tab("results")
    Sys.sleep(20)
    shoot("int-09-results-ready")
    widths("int-09-results-ready")
    press("integration-results-save")
    Sys.sleep(20)
    shoot("int-10-results-done")
    for (section in c("groups", "top", "correlation", "files")) {
        driver$run_js(sprintf("var e = document.querySelector('[id$=section_%s]'); if (e) e.scrollIntoView()", section))
        Sys.sleep(3)
        picture(paste0("int-10-results-section-", section, "-light.png"), "viewport")
    }
    tryShoot({
        driver$run_js("var e = document.querySelector('[data-testid=\"integration-results-param-top_features\"] input'); e.value = 0; $(e).trigger('change')")
        idle()
        driver$run_js("document.querySelector('[id$=section_top]').scrollIntoView()")
        Sys.sleep(2)
        picture("int-11-results-number-refused-light.png", "viewport")
        driver$run_js("var e = document.querySelector('[data-testid=\"integration-results-param-top_features\"] input'); e.value = 10; $(e).trigger('change')")
    })
    tab("enrichment")
    shoot("int-12-enrichment-ready")
    widths("int-12-enrichment-ready")
    tab("record")
    shoot("int-13-record-ready")
    press("integration-record-save")
    Sys.sleep(20)
    shoot("int-14-record-done")
    widths("int-14-record-done")
    # A new model: the pages after it are out of date until they are saved again.
    tab("model")
    driver$run_js(paste0("var e = document.querySelector('[data-testid=\"integration-model-param-num_factors\"] input'); ",
        "e.value = 4; $(e).trigger('change')"))
    idle()
    shoot("int-15-model-settings-changed")
    press("integration-model-run")
    trained()
    shoot("int-16-model-trained-again")
    out_of_date <- function(value, name) {
        tab(value)
        shoot(name)
        text <- js("document.body.innerText")
        note(paste(name, "says out of date"), grepl("out of date", text, ignore.case = TRUE))
        expect_true(grepl("out of date", text, ignore.case = TRUE), info = name)
    }
    out_of_date("results", "int-17-results-out-of-date")
    out_of_date("record", "int-18-record-out-of-date")
    if (wanted("int-14")) expect_true(file.exists(file.path(out, "int-14-record-done-light.png")))
    expect_next_line_made(driver)
})
