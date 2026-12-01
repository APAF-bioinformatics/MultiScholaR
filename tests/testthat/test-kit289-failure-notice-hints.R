# KIT-289 (VAL-434, parked row 13; KIT-115 outcome item 10): the in-process failure notices of the proteomics normalisation
# tab (normalisation, correlation filter Apply and Skip, the RUV-III covariates step) show the whole message, the hint lines
# included, as the same failure already does through the worker. Hand-written, no stored values; each row that fails on the old
# code fails BY VALUE. The texts are drafts for the owner's wording pass (VAL-41).

k289First <- "RUV-III cannot estimate 50 factors from 32 control proteins observed in every sample"
k289Hint <- "choose a smaller k or a larger control set, filter for completeness first, or run normalisation without RUV"

k289CliError <- function(class = "k289_error", ...) {
    tryCatch(cli::cli_abort(c(k289First, i = k289Hint), class = class, ...), error = identity)
}

k289Normalisation <- function(error) {
    notice <- NULL
    logs <- character()
    handleProtNormNormalizationError(error,
        showNotificationFn = function(message, type, duration) notice <<- list(message = message, type = type, duration = duration),
        messageFn = function(text) logs <<- c(logs, text))
    list(notice = notice, logs = logs)
}

k289Correlation <- function(error) {
    notice <- NULL
    logs <- character()
    handleProtNormCorrelationError(error, "Error in correlation workflow:", "Error in correlation filtering:",
        showNotificationFn = function(message, type, duration) notice <<- list(message = message, type = type, duration = duration),
        messageFn = function(text) logs <<- c(logs, text))
    list(notice = notice, logs = logs)
}

k289Covariates <- function(error) {
    notice <- NULL
    logs <- character()
    output <- new.env()
    reportProtNormRuvCovariatesError(error, output, renderTextFn = function(x) x,
        showNotificationFn = function(message, type, duration) notice <<- list(message = message, type = type, duration = duration),
        messageFn = function(text) logs <<- c(logs, text))
    list(notice = notice, logs = logs, summary = output$ruv_covariates_summary)
}

test_that("KIT-289 N1: the normalisation notice shows the hint lines", {
    error <- k289CliError()
    shown <- k289Normalisation(error)
    expect_identical(shown$notice$message, paste("Error in normalization:", conditionMessage(error)))
    expect_match(shown$notice$message, k289Hint, fixed = TRUE)
    expect_identical(c(shown$notice$type, shown$notice$duration), c("error", 10))
})

test_that("KIT-289 N2: the correlation notice shows the hint lines", {
    error <- k289CliError()
    shown <- k289Correlation(error)
    expect_identical(shown$notice$message, paste("Error in correlation filtering:", conditionMessage(error)))
    expect_match(shown$notice$message, k289Hint, fixed = TRUE)
})

test_that("KIT-289 N3: the covariates notice and its summary box show the hint lines", {
    error <- k289CliError()
    shown <- k289Covariates(error)
    expected <- paste("Error computing the RUV-III covariates:", conditionMessage(error))
    expect_identical(shown$notice$message, expected)
    expect_identical(shown$summary, expected)
    expect_identical(shown$logs, expected)
    expect_match(shown$summary, k289Hint, fixed = TRUE)
})

test_that("KIT-289 N4: the removed-files sentence stays on the first line and the hint lines follow", {
    error <- protNormRemovedFilesNotice(k289CliError(class = "prot_norm_own_files_removed"))
    sentence <- omicNormGuardTexts()$removed_then_stopped
    shown <- k289Normalisation(error)
    lines <- strsplit(shown$notice$message, "\n", fixed = TRUE)[[1L]]
    expect_match(lines[[1L]], paste0("^Error in normalization: ", k289First), perl = TRUE)
    expect_true(grepl(sentence, lines[[1L]], fixed = TRUE))
    expect_true(length(lines) > 1L)
    expect_match(paste(lines[-1L], collapse = "\n"), k289Hint, fixed = TRUE)
})

test_that("KIT-289 N5: guards: plain errors, single-line aborts and the log lines are unchanged", {
    plain <- tryCatch(stop("boom"), error = identity)
    expect_identical(k289Normalisation(plain)$notice$message, "Error in normalization: boom")
    expect_identical(k289Normalisation(structure(list(message = "boom"), class = c("simpleError", "error", "condition")))$notice$message,
        "Error in normalization: boom")
    one <- tryCatch(rlang::abort("one line only"), error = identity)
    expect_identical(k289Normalisation(one)$notice$message, "Error in normalization: one line only")
    expect_identical(k289Correlation(one)$notice$message, "Error in correlation filtering: one line only")
    error <- k289CliError()
    expect_identical(k289Normalisation(error)$logs, paste("Error in normalization workflow:", error$message))
    expect_identical(k289Correlation(error)$logs, paste("Error in correlation workflow:", error$message))
    expect_false(grepl(k289Hint, k289Normalisation(error)$logs, fixed = TRUE))
})

test_that("KIT-289 N6: an error raised with a parent also carries the 'Caused by' lines, as the worker path does", {
    error <- tryCatch(cli::cli_abort(k289First, parent = simpleError("the cause"), class = "k289_error"), error = identity)
    shown <- k289Normalisation(error)
    expect_identical(shown$notice$message, paste("Error in normalization:", conditionMessage(error)))
    expect_match(shown$notice$message, "Caused by", fixed = TRUE)
    expect_match(shown$notice$message, "the cause", fixed = TRUE)
})

test_that("KIT-289 N7: colour codes are stripped from the notice", {
    coloured <- simpleError(paste0("\033[1mbold\033[22m ", "first line"))
    expect_identical(k289Normalisation(coloured)$notice$message, "Error in normalization: bold first line")
    expect_identical(k289Correlation(coloured)$notice$message, "Error in correlation filtering: bold first line")
    expect_identical(k289Covariates(coloured)$notice$message, "Error computing the RUV-III covariates: bold first line")
})
