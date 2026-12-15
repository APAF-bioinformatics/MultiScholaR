# KIT-404 (VAL-917): the integration Results text says "supported" is stability with no error rate and gives the measured counts.

kit404Support <- function(unit = "sample", folds = NULL, batch_problem = NULL) {
    list(support = list(enabled = TRUE, refits = 12L, unit = unit, folds = folds, left_out_max = 0.25,
        batch_problem = batch_problem, rule = list(min_median = 0.7, min_lowest = 0.5),
        table = data.frame(reason = "none", stringsAsFactors = FALSE)))
}

test_that("KIT-404: the counts strings exist and carry no format slot", {
    texts <- integrationGuiTexts()
    expect_true("support_counts_sample" %in% names(texts))
    expect_true("support_counts_batch" %in% names(texts))
    expect_false(grepl("%", texts[["support_counts_sample"]], fixed = TRUE))
    expect_false(grepl("%", texts[["support_counts_batch"]], fixed = TRUE))
})

test_that("KIT-404 (AC1): the counts follow the unit the model used", {
    texts <- integrationGuiTexts()
    expect_true("support_counts_sample" %in% names(texts) && "support_counts_batch" %in% names(texts))
    sampleText <- function(x) {
        expect_match(x, "193 of 300", fixed = TRUE)
        expect_match(x, "270 of 279", fixed = TRUE)
        expect_false(grepl("258 of 279", x, fixed = TRUE))
        expect_false(grepl("14 of 300", x, fixed = TRUE))
    }
    sampleText(integrationSupportText(kit404Support("sample"), texts))
    sampleText(integrationSupportText(kit404Support("sample", folds = 10L), texts))
    # Batches folded into ten groups: about a tenth left out, so the sample sentence.
    sampleText(integrationSupportText(kit404Support("batch", folds = 10L), texts))
    batch <- integrationSupportText(kit404Support("batch"), texts)
    expect_match(batch, "14 of 300", fixed = TRUE)
    expect_match(batch, "258 of 279", fixed = TRUE)
    expect_match(batch, "70 of 86", fixed = TRUE)
    expect_false(grepl("193 of 300", batch, fixed = TRUE))
    expect_false(grepl("270 of 279", batch, fixed = TRUE))
    expect_match(batch, "about a quarter of the samples", fixed = TRUE)
    # "0 of 62" and "0 of 88" are quoted with their batch shares in the same sentence.
    sentence <- grep("0 of 62", strsplit(batch, "(?<=\\.) ", perl = TRUE)[[1L]], value = TRUE, fixed = TRUE)
    expect_length(sentence, 1L)
    expect_match(sentence, "0 of 88", fixed = TRUE)
    expect_match(sentence, "a quarter of the samples", fixed = TRUE)
    expect_match(sentence, "with a third", fixed = TRUE)
    expect_false(grepl("(?<![0-9])0 of 86", batch, perl = TRUE))
    expect_false(grepl("0 of 151", batch, fixed = TRUE))
})

test_that("KIT-404 (AC2): the intro says stability, no error rate, not calibrated", {
    intro <- integrationGuiTexts()[["support_intro"]]
    expect_match(intro, "no error rate", fixed = TRUE)
    expect_match(intro, "have not been calibrated", fixed = TRUE)
    expect_false(grepl("These cut-offs are provisional.", intro, fixed = TRUE))
    expect_false(grepl("(DRAFT)", intro, fixed = TRUE))
    # No unfilled slot: the existing arguments fill every one.
    filled <- sprintf(intro, 12L, "one sample", 25L, "0.70", "0.50")
    expect_false(grepl("%[ds]|%%", filled))
})

test_that("KIT-404 (AC3): the counts come after the intro and before the batch note", {
    texts <- integrationGuiTexts()
    text <- integrationSupportText(kit404Support("sample", batch_problem = "a batch holds more than a quarter of the samples"), texts)
    pos <- function(x) regexpr(x, text, fixed = TRUE)[[1L]]
    expect_true(pos("have not been calibrated") > 0L)
    expect_true(pos("have not been calibrated") < pos("193 of 300"))
    expect_true(pos("193 of 300") > 0L && pos("193 of 300") < pos("The batch you declared was not used"))
})

test_that("KIT-404 (AC4): the Model tab help carries the quarter sentence and the caution, in order", {
    help <- integrationGuiTexts()[["help_support_check"]]
    for (x in c("193 of 300", "14 of 300", "70 of 86", "13 of 24", "16 of 86", "6 of 86", "at least four")) {
        # Exact match: "6 of 86" must not pass on "16 of 86" alone.
        expect_match(help, paste0("(?<![0-9])", x), perl = TRUE)
    }
    expect_length(gregexpr("(?<![0-9])6 of 86", help, perl = TRUE)[[1L]], 1L)
    expect_false(grepl("at least three", help, fixed = TRUE))
    expect_false(grepl("(DRAFT)", help, fixed = TRUE))
    pos <- function(x) regexpr(x, help, fixed = TRUE)[[1L]]
    expect_true(pos("Otherwise one sample is left out at a time.") > 0L)
    expect_true(pos("Otherwise one sample is left out at a time.") < pos("The quarter is a working limit."))
    expect_true(pos("The quarter is a working limit.") < pos("Passing this check does not show"))
    expect_true(pos("Passing this check does not show") < pos("This adds up to 24 more"))
})

test_that("KIT-404 (AC7): the four strings carry the KIT-404 comment", {
    path <- testthat::test_path("..", "..", "R", "utils_integration_gui.R")
    testthat::skip_if_not(file.exists(path))
    lines <- readLines(path, warn = FALSE)
    for (key in c("support_intro", "support_counts_sample", "support_counts_batch", "help_support_check")) {
        at <- grep(paste0("^\\s*", key, " = "), lines)
        expect_length(at, 1L)
        expect_true(any(grepl("# KIT-404 (DRAFT, VAL-917", lines[max(1L, at - 3L):(at - 1L)], fixed = TRUE)), info = key)
    }
})

test_that("KIT-404 guards: the four non-counts cases and the status words are unchanged", {
    texts <- integrationGuiTexts()
    off <- list(support = list(enabled = FALSE, refits = 0L, table = data.frame(reason = "turned_off")))
    expect_identical(integrationSupportText(off, texts), texts[["support_not_assessed_turned_off"]])
    few <- list(support = list(enabled = TRUE, refits = 0L, table = data.frame(reason = "too_few_samples")))
    expect_identical(integrationSupportText(few, texts), texts[["support_not_assessed_too_few_samples"]])
    failed <- list(support = list(enabled = TRUE, refits = 0L, table = data.frame(reason = "refits_failed")))
    expect_identical(integrationSupportText(failed, texts), texts[["support_not_assessed_refits_failed"]])
    expect_identical(integrationSupportText(list(support = NULL), texts), texts[["support_not_assessed"]])
    expect_match(texts[["help_support_check"]], "a quarter of the samples", fixed = TRUE)
    expect_identical(texts[["support_status_supported"]], "supported")
    expect_identical(texts[["support_status_not_supported"]], "not supported")
    expect_identical(texts[["support_status_not_assessed"]], "not assessed")
})
