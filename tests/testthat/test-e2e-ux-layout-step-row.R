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
        expect_identical(seen, paste0(states$word, "|true"), info = width)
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
