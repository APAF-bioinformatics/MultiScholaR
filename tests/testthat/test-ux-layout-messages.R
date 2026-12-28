# Passing messages: at most two plain ones, errors and lasting ones kept, none over the action bar.
library(testthat)

test_that("plain passing messages give way to two, and no message stands over the action bar", {
    skip_if_not_installed("chromote")
    skip_on_cran()
    browser <- tryCatch(chromote::ChromoteSession$new(width = 1366, height = 768), error = function(e) NULL)
    skip_if(is.null(browser), "no browser")
    on.exit(browser$close(), add = TRUE)
    note <- function(id, class = "") sprintf("<div class='shiny-notification %s' id='%s'>%s</div>", class, id, id)
    page <- tempfile(fileext = ".html")
    writeLines(paste0("<html><head><style>#shiny-notification-panel{position:fixed;bottom:0;right:0;width:250px}",
        "body{margin:0}.shiny-notification{height:60px}", appAccessibilityCss(), "</style>",
        "<script>window.jQuery = function(n) { return { data: function() { return n.id.indexOf('passing') === 0; },",
        " on: function() {} }; }; window.jQuery.fn = {};</script></head><body>",
        "<div class='omic-bar' style='position:absolute;top:600px;height:60px;width:100%'>bar</div>",
        "<div id='shiny-notification-panel'>", note("passing1"), note("passing2"), note("error", "shiny-notification-error"),
        note("lasting"), note("passing3"), "</div><script>", appAccessibilityScript(), "</script></body></html>"), page)
    browser$Page$navigate(paste0("file://", normalizePath(page, winslash = "/")))
    Sys.sleep(2)
    value <- function(js) browser$Runtime$evaluate(js, returnByValue = TRUE, timeout_ = 20)$result$value
    expect_identical(value(paste0("Array.from(document.querySelectorAll('.shiny-notification')).filter(function(n) {",
        " return !n.hidden; }).map(function(n) { return n.id; }).join(',')")), "passing2,error,lasting,passing3")
    expect_true(value(paste0("document.getElementById('shiny-notification-panel').getBoundingClientRect().bottom <= ",
        "document.querySelector('.omic-bar').getBoundingClientRect().top")))
})
