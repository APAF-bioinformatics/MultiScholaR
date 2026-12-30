# The Normalisation page's two tables with a coloured cell, drawn in a browser with the app's own styles, in both themes:
# the text of every coloured cell stands out from what is behind it (at least 4.5 to 1). Synthetic values.
library(testthat)

test_that("the text of the coloured cells can be read in both themes", {
    skip_if_not_installed("chromote")
    skip_on_cran()
    browser <- tryCatch(chromote::ChromoteSession$new(), error = function(e) NULL)
    skip_if(is.null(browser), "no browser")
    on.exit(browser$close(), add = TRUE)
    itsd <- omicNormItsdCandidateStyle(DT::datatable(data.frame(feature_id = c("A", "B"), is_candidate = c(TRUE, FALSE)),
        rownames = FALSE, width = "600px"))
    testthat::local_mocked_bindings(resolveProtNormRuvOptimizationTable = function(normData) NULL)
    ruv <- shiny::isolate(renderProtNormRuvOptimizationTable(
        list(ruv_optimization_result = list(best_percentage = 2)), renderDataTableFn = function(expr, ...) expr,
        prepareOptimizationResultsTableFn = function(x) list(hasResults = TRUE, bestPercentage = 2,
            results = data.frame(percentage = c(1, 2, 3), separation = c(0.1, 0.4, 0.2)))))
    styles <- paste(unlist(regmatches(as.character(htmltools::renderTags(app_ui(NULL))$html),
        gregexpr("(?s)<style[^>]*>.*?</style>", as.character(htmltools::renderTags(app_ui(NULL))$html), perl = TRUE))),
        collapse = "\n")
    head <- paste(as.character(htmltools::renderTags(app_ui(NULL))$head),
        collapse = "\n")
    styles <- paste(styles, paste(unlist(regmatches(head, gregexpr("(?s)<style[^>]*>.*?</style>", head, perl = TRUE))),
        collapse = "\n"))
    expect_match(styles, "body.dark-mode table.dataTable", fixed = TRUE)
    folder <- withr::local_tempdir()
    page <- file.path(folder, "tables.html")
    htmltools::save_html(htmltools::tagList(htmltools::HTML(styles),
        htmltools::div(id = "itsd", itsd), htmltools::div(id = "ruv", ruv)), page, libdir = "lib")
    browser$Page$navigate(paste0("file://", normalizePath(page, winslash = "/")))
    Sys.sleep(3)
    # Every cell the table coloured itself: its text against the first ground behind it that is not see-through.
    script <- paste0("(function() {",
        "function rgb(c) { return (c.match(/[0-9.]+/g) || []).map(Number); }",
        "function lum(c) { var v = c.slice(0, 3).map(function(x) { x /= 255; ",
        "return x <= 0.03928 ? x / 12.92 : Math.pow((x + 0.055) / 1.055, 2.4); }); ",
        "return 0.2126 * v[0] + 0.7152 * v[1] + 0.0722 * v[2]; }",
        "function ground(e) { while (e) { var c = rgb(getComputedStyle(e).backgroundColor); ",
        "if (c.length < 4 || c[3] > 0.5) { if (c.length) return c; } e = e.parentElement; } return [255, 255, 255]; }",
        "return ['itsd', 'ruv'].map(function(id) { var cells = Array.from(document.querySelectorAll('#' + id + ' td'))",
        ".filter(function(td) { return td.style.backgroundColor; }); var worst = Math.min.apply(null, cells.map(function(td) {",
        "var a = lum(rgb(getComputedStyle(td).color)), b = lum(ground(td)); ",
        "return (Math.max(a, b) + 0.05) / (Math.min(a, b) + 0.05); })); return id + ' ' + cells.length + ' ' + worst.toFixed(2); })",
        ".join(';'); })()")
    for (theme in c("light", "dark")) {
        browser$Runtime$evaluate(sprintf("document.body.classList.toggle('dark-mode', %s)", tolower(theme == "dark")))
        Sys.sleep(1)
        read <- browser$Runtime$evaluate(script, returnByValue = TRUE, timeout_ = 20)$result$value
        message("CONTRAST ", theme, ": ", read)
        for (table in strsplit(read, ";", fixed = TRUE)[[1L]]) {
            parts <- strsplit(table, " ", fixed = TRUE)[[1L]]
            expect_gt(as.integer(parts[[2L]]), 0L, label = paste(theme, table))
            expect_gte(as.numeric(parts[[3L]]), 4.5, label = paste(theme, table))
        }
    }
})
