# P-7: every message that asks to report something leads to the issue page, says what to attach, that logs can hold
# sample names and file paths, and that the page is public.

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
