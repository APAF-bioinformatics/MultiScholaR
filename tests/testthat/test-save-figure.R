# A PDF figure keeps the letters of the names in it.

sfPlot <- function() ggplot2::ggplot(data.frame(x = 1:3, y = c("\u03b1-tocopherol", "Jos\u00e9", "cafe\u0301")),
    ggplot2::aes(x, y)) + ggplot2::geom_point()

test_that("a PDF with Greek and accented names is written without losing a letter", {
    testthat::skip_if_not(isTRUE(unname(capabilities("cairo"))), "R has no Cairo graphics")
    path <- withr::local_tempfile(fileext = ".pdf")
    expect_no_warning(saveFigureFile(path, sfPlot(), width = 5, height = 3, units = "in", dpi = 300, bg = "white"))
    expect_gt(file.size(path), 0)
    expect_null(saveFigurePdfNote(path))
})

test_that("without Cairo the figure is still written, and the page is told", {
    path <- withr::local_tempfile(fileext = ".pdf")
    suppressWarnings(saveFigureFile(path, sfPlot(), width = 5, height = 3, cairo = FALSE))
    expect_gt(file.size(path), 0)
    expect_match(saveFigurePdfNote(path, cairo = FALSE), "no Cairo graphics", fixed = TRUE)
    expect_null(saveFigurePdfNote("a.png", cairo = FALSE))
})

test_that("the enrichment plot's PDF keeps a Greek term", {
    testthat::skip_if_not(isTRUE(unname(capabilities("cairo"))), "R has no Cairo graphics")
    terms <- data.frame(ID = "p1", Description = "\u03b1-tocopherol metabolism", pvalue = 0.001, p.adjust = 0.01,
        Direction = "Up", stringsAsFactors = FALSE)
    value <- list(database = "kegg", factor = "Factor1", view = "metabolomics", terms = terms)
    dir <- withr::local_tempdir()
    expect_no_warning(written <- integrationEnrichmentWriteFiles(value, "e", dir, dir))
    expect_length(written$figures, 2L)
})
