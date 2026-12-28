# P-7: every message that asks to report something leads to the issue page, says what to attach, that logs can hold
# sample names and file paths, and that the page is public. D5: at first start the theme is the computer's.

issuesUrl <- "https://github.com/APAF-bioinformatics/MultiScholaR/issues"

expectReportsProperly <- function(text) {
    expect_match(text, issuesUrl, fixed = TRUE)
    expect_match(text, "sample names and file paths", fixed = TRUE)
    expect_match(text, "public", fixed = TRUE)
}

test_that("the addresses are in one place, the issue page is the package's own, and no e-mail is shown while none is given", {
    settings <- reportProblemSettings()
    expect_identical(settings$issues, issuesUrl)
    expect_identical(settings$issues, utils::packageDescription("MultiScholaR")$BugReports)
    expect_no_match(reportProblemText(list(issues = issuesUrl, email = "")), "mail")
    expect_match(reportProblemText(list(issues = issuesUrl, email = "a@example.org")),
        "You can also send them by e-mail to a@example.org.", fixed = TRUE)
})

test_that("the hint after a failed report gives the issue page and names both log files", {
    withr::local_envvar(MSR_BUNDLE = "/opt/msr")
    hint <- workflowSummaryFailureHint()
    expectReportsProperly(hint)
    expect_match(hint, "r-*.log and shell-*.log", fixed = TRUE)
    expect_match(hint, "Help > Open the logs folder", fixed = TRUE)
})

test_that("the refusal that asks to be reported gives the issue page, in the message and on screen", {
    refused <- tryCatch(integrationEnrichmentRefuse("integration_enrichment_release_unreadable", "the reply"),
        error = function(error) error)
    expectReportsProperly(conditionMessage(refused))
    expectReportsProperly(refused$sentence)
    expect_match(conditionMessage(refused), "(the reply)", fixed = TRUE)
})

test_that("no message of the package asks to send something without saying where", {
    namespace <- asNamespace("MultiScholaR")
    strings <- function(value) {
        if (is.character(value)) return(value)
        if (is.function(value)) value <- body(value)
        if (is.call(value) || is.list(value) || is.expression(value)) return(unlist(lapply(as.list(value), strings)))
        character()
    }
    found <- unlist(lapply(mget(ls(namespace, all.names = TRUE), envir = namespace), strings), use.names = FALSE)
    asking <- grep("to support\\.|send (the|us|them|these)\\b[^.]*(file|log)", found, value = TRUE, ignore.case = TRUE)
    expect_identical(asking[!grepl(issuesUrl, asking, fixed = TRUE)], character())
})

# The application's page as a browser draws it, on a computer set to `scheme`, with `stored` as the browser's choice.
themeOfThePage <- function(scheme, stored = NULL, envir = parent.frame()) {
    page <- htmltools::renderTags(app_ui(NULL))
    probe <- "<script>window.darkAtFirstScript = document.body.classList.contains('dark-mode');</script>"
    html <- sub("(<body[^>]*>)", paste0("\\1", probe), as.character(page$html))
    setup <- if (is.null(stored)) "localStorage.clear();" else sprintf("localStorage.setItem('darkMode', '%s');", stored)
    file <- withr::local_tempfile(fileext = ".html", .local_envir = envir)
    writeLines(paste0("<!doctype html><html><head><meta charset=\"utf-8\"><script>", setup, "</script>",
        as.character(page$head), "</head>", html, "</html>"), file, useBytes = TRUE)
    browser <- chromote::ChromoteSession$new()
    withr::defer(browser$close(), envir = envir)
    browser$Emulation$setEmulatedMedia(features = list(list(name = "prefers-color-scheme", value = scheme)))
    browser$Page$navigate(paste0("file://", file))
    Sys.sleep(3)
    evaluate <- function(script) browser$Runtime$evaluate(script, returnByValue = TRUE)$result$value
    list(first = evaluate("window.darkAtFirstScript"), dark = evaluate("document.body.classList.contains('dark-mode')"),
        stored = evaluate("localStorage.getItem('darkMode')"))
}

test_that("D5: at first start the page follows the computer, and nothing is stored as a choice", {
    skip_if_not_installed("chromote")
    light <- themeOfThePage("light")
    expect_false(light$dark)
    expect_null(light$stored)
    dark <- themeOfThePage("dark")
    expect_true(dark$dark)
    expect_true(dark$first) # before the page's first script, so no flash of the light theme
    expect_null(dark$stored)
})

test_that("D5: a choice the user made is kept over the computer's setting", {
    skip_if_not_installed("chromote")
    expect_true(themeOfThePage("light", "true")$dark)
    expect_false(themeOfThePage("dark", "false")$dark)
})
