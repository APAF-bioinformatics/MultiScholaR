# A project keeps its own copy of the report template. A sentence that is withdrawn must stay as an earlier version
# wrote it, or that project's report keeps fixed values and lacks sentences. The excerpts are of the templates as they
# were before the spelling round.
library(testthat)

.uxt_excerpts <- function() list.files(testthat::test_path("..", "testdata", "report-withdrawn"), full.names = TRUE)

test_that("every withdrawn sentence is one an earlier template holds", {
    texts <- vapply(.uxt_excerpts(), function(f) paste(readLines(f, warn = FALSE), collapse = "\n"), "")
    expect_gt(length(texts), 0L)
    for (sentence in workflowReportWithdrawnSentences()) {
        expect_true(any(grepl(sentence, texts, fixed = TRUE)), info = sentence)
    }
})

test_that("an old lipidomics, metabolomics, proteomics or transcriptomics template is replaced by the current one", {
    for (file in .uxt_excerpts()) {
        name <- basename(file)
        omic <- if (grepl("^(lipidomics|metabolomics|transcriptomics)", name)) sub("_report[.]rmd$", "", name) else "proteomics"
        packaged <- system.file("reports", omic, name, package = "MultiScholaR")
        if (!nzchar(packaged)) packaged <- testthat::test_path("..", "..", "inst", "reports", omic, name)
        expect_true(file.exists(packaged), info = name)
        folder <- withr::local_tempdir()
        own <- file.path(folder, name)
        file.copy(file, own)
        expect_true(workflowReportReplaceWithdrawn(own, packaged, function(...) NULL), info = name)
        expect_identical(readLines(own), readLines(packaged), info = name)
    }
})
