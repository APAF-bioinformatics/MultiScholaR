# G2-24: what a user reads is in plain words, without the package's internal vocabulary.

ldwForbidden <- "\\bnative\\b|\\bpointer\\b|\\blegacy\\b|state requires|artifacts missing"

# The sentences written into calls that show text on a page, in a notice or as an error of a step. Console logs are left out,
# and so are `cli_abort` calls: those report a broken stored state, which a refusal replaces where a user can cause it.
ldwShownStrings <- function(files) {
    shown <- c("showNotification", "helpText", "modalDialog", "need", "node", "stop")
    found <- character()
    walk <- function(expression, inside, file) {
        if (is.character(expression)) {
            if (inside) {
                hit <- grepl(ldwForbidden, expression, ignore.case = TRUE) & grepl(" ", expression)
                found <<- c(found, sprintf("%s: %s", basename(file), expression[hit])[seq_len(sum(hit))])
            }
            return(invisible(NULL))
        }
        if (is.call(expression)) {
            name <- sub("^.*::", "", paste(deparse(expression[[1L]], width.cutoff = 500L), collapse = ""))
            if (name %in% c("cat", "message", "log_info", "log_warn", "log_error", "log_debug", "cli_abort", "warning")) {
                return(invisible(NULL))
            }
            inside <- inside || name %in% shown
        } else if (!is.pairlist(expression)) {
            return(invisible(NULL))
        }
        parts <- as.list(expression)
        for (i in seq_along(parts)) if (!identical(parts[[i]], quote(expr = ))) walk(parts[[i]], inside, file)
    }
    for (file in files) for (expression in parse(file, keep.source = FALSE)) walk(expression, FALSE, file)
    found
}

test_that("no text shown on a page, in a notice or as an error uses internal words", {
    files <- list.files(testthat::test_path("..", "..", "R"), "[.]R$", full.names = TRUE)
    skip_if(!length(files), "the source files are not available")
    expect_identical(ldwShownStrings(files), character())
})

test_that("the refusal texts of sessions and checkpoints use no internal words", {
    texts <- unlist(c(lapply(c("proteomics", "lipidomics", "metabolomics", "transcriptomics"), trxSessionRefusalTexts),
        list(diaPeptideCheckpointRefusalTexts())))
    expect_identical(grep(ldwForbidden, unname(texts), ignore.case = TRUE, value = TRUE), character())
})

test_that("a search-results file that is not a table is refused in words about the file", {
    root <- withr::local_tempdir()
    pdf <- file.path(root, "report.tsv")
    writeBin(c(charToRaw("%PDF-1.7\n"), as.raw(c(226L, 227L, 207L, 211L, 10L))), pdf)
    expect_error(importProteomicsData("diann", pdf, logError = function(...) NULL),
        "report.tsv is not a text table: it is a PDF", fixed = TRUE)
    workbook <- file.path(root, "export.xlsx")
    writeLines("not a workbook", workbook)
    expect_error(importProteomicsData("pd_tmt", workbook, logError = function(...) NULL),
        "export.xlsx could not be read as a table", fixed = TRUE)
    maxquant <- file.path(root, "other.txt")
    writeLines(c("Protein IDs\tCount", "P1\t2"), maxquant)
    expect_error(importProteomicsData("maxquant", maxquant, logError = function(...) NULL),
        "has no MaxQuant intensity columns", fixed = TRUE)
})
