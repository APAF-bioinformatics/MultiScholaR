# The step row in a browser, at a laptop's two usual widths: every state carries its word and fits, a change of the
# comparisons alone reads Done, and a summary link in an amber box can be read in both themes.
library(testthat)

test_that("each step carries its word at 1366 and 1024 wide, and an amber box's summary link is readable", {
    skip_if_no_e2e_browser()
    skip_if_not_installed("shinytest2")
    testthat::local_mocked_bindings(workflowDaResultStatus = function(manager) "current")
    bus <- shiny::reactiveValues(config_list = list(), contrasts_tbl = data.frame(contrasts = "KO-WT"),
        tab_status = list(setup_import = "complete", design_matrix = "complete", quality_control = "complete",
            normalization = "complete", differential_analysis = "complete", session_summary = "pending"))
    # the comparisons alone were changed after the analysis
    after <- shiny::isolate({
        applyOmicsDesignUnchanged(bus, list(contrasts_tbl = data.frame(contrasts = c("KO-WT", "OE-WT")),
            config_list = list()), "differential_analysis", notify = function(...) NULL)
        omicFactStates("lipidomics", omicSavedFacts(bus))
    })
    expect_identical(after$state[after$key == "differential_analysis"], "done")
    others <- c("now", "optional", "wait", "skipped", "needed", "not_done", "outdated")
    states <- rbind(after[c("value", "name", "state", "word")], data.frame(value = others, name = others,
        state = others, word = unname(omicStepWords()[others])))
    tabs <- lapply(seq_len(nrow(states)), \(i) shiny::tabPanel(states$name[[i]], value = states$value[[i]], "page"))
    ui <- shiny::fluidPage(appAccessibilityHead(),
        omicPageFrameUi(shiny::NS("x"), list(omic = "Lipidomics"), NULL, states),
        do.call(shiny::tabsetPanel, tabs),
        shiny::div(class = "omic-card", shiny::div(class = "alert alert-warning",
            shiny::tags$details(shiny::tags$summary("Technical detail"), "text"))))
    driver <- shinytest2::AppDriver$new(shiny::shinyApp(ui, function(input, output, session) NULL),
        name = "layout-step-row", load_timeout = 120000L, width = 1366L, height = 800L)
    withr::defer(driver$stop())
    driver$wait_for_js("document.querySelectorAll('.omic-step-word').length >= 13", timeout = 60000L)
    for (width in c(1366L, 1024L)) {
        driver$set_window_size(width = width, height = 800L)
        Sys.sleep(1)
        seen <- unlist(driver$get_js(paste0("Array.from(document.querySelectorAll('ul.omic-steps > li > a')).map(",
            "function(a) { var w = a.querySelector('.omic-step-word'); return [w.textContent,",
            " w.offsetParent !== null && a.scrollWidth <= a.clientWidth + 1].join('|'); })")))
        expect_identical(seen, paste0(states$word, "|true"), info = as.character(width))
        expect_lte(driver$get_js("document.documentElement.scrollWidth - document.documentElement.clientWidth"), 0)
    }
    # the WCAG ratio of the link's ink to the first painted ground behind it
    ratio <- paste0("(function() { var s = document.querySelector('.alert summary'); ",
        "function rgb(c) { return c.match(/[0-9.]+/g).map(Number); } ",
        "function lum(c) { var v = rgb(c).slice(0, 3).map(function(x) { x /= 255; return x <= 0.04045 ? x / 12.92 : ",
        "Math.pow((x + 0.055) / 1.055, 2.4); }); return 0.2126 * v[0] + 0.7152 * v[1] + 0.0722 * v[2]; } ",
        "var e = s, ground; while (e) { ground = getComputedStyle(e).backgroundColor; var c = rgb(ground); ",
        "if (c.length < 4 || c[3] > 0) break; e = e.parentElement; } ",
        "var a = lum(getComputedStyle(s).color), b = lum(ground); ",
        "return (Math.max(a, b) + 0.05) / (Math.min(a, b) + 0.05); })()")
    for (dark in c(FALSE, TRUE)) {
        driver$run_js(sprintf("document.body.classList.toggle('dark-mode', %s)", tolower(dark)))
        Sys.sleep(1)
        expect_gte(driver$get_js(ratio), 4.5)
    }
})

# The app's sidebar takes 230 px from a window of 768 px or wider.
stepRowPage <- function(...) {
    shiny::fluidPage(appAccessibilityHead(),
        shiny::tags$head(shiny::tags$style("@media (min-width: 768px) { .beside { margin-left: 230px; } }")),
        shiny::div(class = "beside", ...))
}

test_that("six and seven steps stand in one row at 1024 wide and in even rows when narrower, words whole", {
    skip_if_no_e2e_browser()
    skip_if_not_installed("shinytest2")
    pages <- lapply(c("proteomics", "lipidomics", "integration", "metabolomics", "transcriptomics"), function(omic) {
        tabs <- omicPageTabs(omic)
        value <- vapply(tabs, `[[`, "", "value")
        states <- data.frame(value = paste0(omic, "-", value), name = value, state = "wait",
            word = unname(omicStepWords()[["wait"]]))
        titles <- lapply(tabs, \(tab) shiny::tagList(if (!is.null(tab$icon)) shiny::icon(tab$icon), trimws(tab$title)))
        shiny::div(id = paste0("box-", omic), omicPageFrameUi(shiny::NS(omic), list(omic = omic), NULL, states),
            do.call(shiny::tabsetPanel, c(list(id = omic), Map(\(title, v) shiny::tabPanel(title, value = v, "page"),
                titles, states$value))))
    })
    driver <- shinytest2::AppDriver$new(shiny::shinyApp(stepRowPage(pages), function(input, output, session) NULL),
        name = "layout-step-rows", load_timeout = 120000L, width = 1366L, height = 800L)
    withr::defer(driver$stop())
    driver$wait_for_js("document.querySelectorAll('ul.omic-steps .omic-step-word').length >= 31", timeout = 60000L)
    for (width in c(1366L, 1024L, 1002L, 960L, 800L, 640L)) {
        driver$set_window_size(width = width, height = 800L)
        Sys.sleep(1)
        rows <- lapply(seq_along(pages), function(i) as.integer(unlist(driver$get_js(paste0(
            "(function() { var rows = {}; document.querySelectorAll('ul.omic-steps')[", i - 1L, "]",
            ".querySelectorAll(':scope > li').forEach(function(li) { rows[li.offsetTop] = (rows[li.offsetTop] || 0) + 1; });",
            " return Object.keys(rows).sort(function(a, b) { return a - b; }).map(function(k) { return rows[k]; }); })()")))))
        if (width >= 1024L) expect_identical(lengths(rows), rep(1L, length(pages)), info = as.character(width))
        expect_gte(min(unlist(rows)), 3L)
        # up to 1010 wide seven steps are already four and three (in the app six and one stood at 1001 to 1004)
        if (width == 1002L) for (row in Filter(\(row) sum(row) == 7L, rows)) expect_identical(row, c(4L, 3L))
        expect_true(driver$get_js(paste0("Array.from(document.querySelectorAll('ul.omic-steps > li > a'))",
            ".every(function(a) { return a.scrollWidth <= a.clientWidth + 1; })")), info = as.character(width))
        # MULTISCHOLAR_STEPROW_DIR: a picture of each omic's row, for a person to look at
        out <- Sys.getenv("MULTISCHOLAR_STEPROW_DIR")
        if (nzchar(out) && width %in% c(1024L, 640L)) {
            for (omic in c("proteomics", "lipidomics", "integration", "metabolomics", "transcriptomics")) {
                driver$get_screenshot(file.path(out, sprintf("steps-%s-%d.png", omic, width)),
                    selector = paste0("#box-", omic))
            }
        }
    }
})

test_that("the factor summary keeps its last column on the page, numbers on one line and, to six data sets, words whole", {
    skip_if_no_e2e_browser()
    skip_if_not_installed("shinytest2")
    views <- c("lipidomics_LCMS_Pos", "lipidomics_LCMS_Neg", "metabolomics_LCMS_Pos", "metabolomics_GCMS",
        "proteomics", "transcriptomics", "lipidomics_GCMS", "metabolomics_LCMS_Neg")
    counts <- c(2L, 6L, 8L)
    # the app's result card (utils_page_frame.R .omic-card)
    card <- "padding: 12px 14px; border: 1px solid #767e88; border-left-width: 6px;"
    heading <- function(name) shiny::tags$th(shiny::HTML(integrationHeadingBreaks(name)))
    one <- function(n) {
        heads <- c("Factor", "Variation between groups (%)", "Adjusted p-value",
            sprintf("Explained in %s (%%)", views[seq_len(n)]))
        shiny::div(class = "omic-card", style = card, shiny::div(id = paste0("region-", n), style = "overflow-x: auto;",
            shiny::div(`data-testid` = "integration-results-summary-table",
                shiny::tags$table(class = "table shiny-table spacing-s", style = "width: auto;",
                    shiny::tags$thead(shiny::tags$tr(lapply(heads, heading))),
                    shiny::tags$tbody(shiny::tags$tr(lapply(c("Factor1", "99.2", "3.45e-05", rep("14.27", n)),
                        shiny::tags$td)))))))
    }
    # "All factors in one table" beside it, with six data sets
    all <- c("Factor", views[1:6], "Between the groups", "Support check")
    second <- shiny::div(class = "omic-card", style = card, shiny::div(`data-testid` = "integration-results-summary",
        shiny::div(id = "region-all", style = "overflow-x: auto;",
            shiny::tags$table(class = "table table-condensed table-bordered",
                shiny::tags$thead(shiny::tags$tr(lapply(all, heading))),
                shiny::tags$tbody(shiny::tags$tr(lapply(c("Factor1", rep("14.27", 6L), "99.2%, adjusted p = 0.001",
                    "Supported"), shiny::tags$td)))))))
    # the app's page has its scroll bar, which takes 15 px of the width
    ui <- stepRowPage(integrationLayoutHead(), shiny::tags$head(shiny::tags$style("html { overflow-y: scroll; }")),
        shiny::div(class = "integration-page", lapply(counts, one), second))
    driver <- shinytest2::AppDriver$new(shiny::shinyApp(ui, function(input, output, session) NULL),
        name = "layout-factor-summary", load_timeout = 120000L, width = 1366L, height = 800L)
    withr::defer(driver$stop())
    # the number of lines each text takes: one client rect per line
    lines <- "function lines(node, from, to) { var r = document.createRange(); r.setStart(node, from); r.setEnd(node, to); return new Set(Array.from(r.getClientRects()).map(function(b) { return Math.round(b.top); })).size; }"
    for (width in c(1366L, 1280L, 1024L)) {
        driver$set_window_size(width = width, height = 800L)
        Sys.sleep(1)
        expect_lte(driver$get_js(
            "(function() { var r = document.getElementById('region-all'); return r.scrollWidth - r.clientWidth; })()"),
            0, label = paste(width, "all factors"))
        # as narrow as in the app: its card holds 714 px at 1024 wide
        if (width == 1024L) expect_lte(driver$get_js("document.getElementById('region-6').clientWidth"), 714)
        expect_identical(as.character(driver$get_js(sprintf(paste0("(function() { %s var cut = [];",
            " document.querySelectorAll('#region-all td').forEach(function(c) { var t = c.firstChild, m,",
            " w = c.cellIndex === 0 || c.cellIndex > 6 ? /[^ ]+/g : (c.tagName === 'TD' ? /[^]+/g : /(?!)/g);",
            " while ((m = w.exec(t.data))) if (lines(t, m.index, m.index + m[0].length) > 1) cut.push(m[0]); });",
            " return cut.join(); })()"), lines))), "", info = paste(width, "all factors"))
        for (n in counts) {
            info <- paste(width, n, "data sets")
            expect_lte(driver$get_js(sprintf(
                "(function() { var r = document.getElementById('region-%d'); return r.scrollWidth - r.clientWidth; })()", n)),
                0, label = info)
            expect_identical(driver$get_js(sprintf(paste0("(function() { %s return Array.from(document.querySelectorAll(",
                "'#region-%d td')).filter(function(c) { return lines(c.firstChild, 0, c.firstChild.length) > 1; }).length; })()"),
                lines, n)), 0L, info = info)
            # from 1200 px up no word of a heading is split, a data set's name breaking only after its underscores
            if (width >= 1280L) {
                expect_identical(as.character(driver$get_js(sprintf(paste0("(function() { %s var cut = [];",
                    " document.querySelectorAll('#region-%d th, #region-all th').forEach(function(c) {",
                    " Array.from(c.childNodes).flatMap(function(n) { return n.nodeType === 3 ? [n] : Array.from(n.childNodes); }).forEach(function(t) { if (t.nodeType !== 3) return; var m, w = /[^ _]+_?/g;",
                    " while ((m = w.exec(t.data))) if (lines(t, m.index, m.index + m[0].length) > 1) cut.push(m[0]); }); });",
                    " return cut.join(); })()"), lines, n))), "", info = info)
                # the text of a heading is the name as it is
                expect_identical(driver$get_js(sprintf(
                    "document.querySelector('#region-%d th:nth-child(4)').textContent", n)),
                    sprintf("Explained in %s (%%)", views[[1L]]), info = info)
            }
            if (n <= 6L) {
                expect_identical(as.character(driver$get_js(sprintf(paste0("(function() { %s var cut = [];",
                    " document.querySelectorAll('#region-%d th').forEach(function(c) { Array.from(c.childNodes).flatMap(function(n) { return n.nodeType === 3 ? [n] : Array.from(n.childNodes); }).forEach(function(t) {",
                    " if (t.nodeType !== 3) return; var m, w = /\\b(Factor|Variation|between|groups|Adjusted|Explained)\\b/g;",
                    " while ((m = w.exec(t.data))) if (lines(t, m.index, m.index + m[0].length) > 1) cut.push(m[0]); }); });",
                    " return cut.join(); })()"),
                    lines, n))), "", info = info)
            }
        }
    }
    out <- Sys.getenv("MULTISCHOLAR_STEPROW_DIR")
    if (nzchar(out)) driver$get_screenshot(file.path(out, "factor-summary-1024.png"))
})
