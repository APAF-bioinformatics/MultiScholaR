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

# Figures drawn on an open device: a base plot, a heat map and a third page in one file.
sfPages <- function() {
    plot(1:3, main = "\u03b1-tocopherol Jos\u00e9")
    stats::heatmap(matrix(c(1:8, 8:1), 4L, dimnames = list(paste0("\u03b2-", 1:4), paste0("\u0394", 1:4))))
    plot(1:3, main = "\u0394KO")
}

# The pages of a PDF written by either device (Cairo compresses the objects that describe them).
sfPageCount <- function(path) {
    bytes <- readBin(path, "raw", file.size(path))
    starts <- grepRaw("[^d]stream\r?\n", bytes, all = TRUE) + 1L
    ends <- grepRaw("endstream", bytes, all = TRUE, fixed = TRUE)
    unpacked <- unlist(lapply(starts, function(start) {
        body <- grepRaw("\n", bytes, offset = start) + 1L
        chunk <- bytes[body:(min(ends[ends > start]) - 1L)]
        tryCatch(suppressWarnings(memDecompress(chunk, "gzip")), error = function(e) NULL)
    }))
    whole <- c(bytes, unpacked)
    text <- rawToChar(whole[whole != as.raw(0L)])
    lengths(regmatches(text, gregexpr("/Type */Page[^s]", text, useBytes = TRUE)))
}

test_that("an open PDF device keeps Greek letters and every page", {
    testthat::skip_if_not(isTRUE(unname(capabilities("cairo"))), "R has no Cairo graphics")
    path <- withr::local_tempfile(fileext = ".pdf")
    expect_no_warning({
        expect_identical(openFigurePdf(path), path)
        sfPages()
        grDevices::dev.off()
    })
    expect_identical(sfPageCount(path), 3L)
})

test_that("without Cairo the device still opens, with every page", {
    path <- withr::local_tempfile(fileext = ".pdf")
    openFigurePdf(path, width = 6, height = 5, cairo = FALSE)
    suppressWarnings(sfPages())
    grDevices::dev.off()
    expect_identical(sfPageCount(path), 3L)
})

# R built with Cairo but unable to load it: the default must see that, not only the build.
test_that("where Cairo cannot be loaded the default still writes the file, says so and leaves the open device", {
    testthat::local_mocked_bindings(figureCairoWorks = function() FALSE)
    earlier <- withr::local_tempfile(fileext = ".pdf")
    grDevices::pdf(earlier)
    device <- grDevices::dev.cur()
    withr::defer(grDevices::dev.off(device))
    saved <- withr::local_tempfile(fileext = ".pdf")
    suppressWarnings(saveFigureFile(saved, sfPlot(), width = 5, height = 3))
    expect_gt(file.size(saved), 0)
    expect_match(saveFigurePdfNote(saved), "no Cairo graphics", fixed = TRUE)
    opened <- withr::local_tempfile(fileext = ".pdf")
    openFigurePdf(opened)
    suppressWarnings(sfPages())
    grDevices::dev.off()
    expect_identical(sfPageCount(opened), 3L)
    expect_identical(grDevices::dev.cur(), device)
})
