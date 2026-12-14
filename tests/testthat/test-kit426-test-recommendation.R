# KIT-426 (VAL-958): the transcriptomics DA tab recommends and pre-selects a test from the design: the Wilcoxon rank-sum test when
# every comparison has 20 or more samples in its smaller group and the model has no unwanted factor or batch, limma-voom when it has
# one or a comparison is not a plain difference of two groups, the edgeR quasi-likelihood test otherwise. Each block opens with an
# `exists()` expectation, so on the base it fails at an assertion and not at a missing function (I407-05).

kit426Has <- function(...) {
    names <- c(...)
    present <- vapply(names, exists, NA, envir = asNamespace("MultiScholaR"), inherits = FALSE)
    testthat::expect_true(all(present), info = paste("missing:", paste(names[!present], collapse = ", ")))
    all(present)
}

kit426Entries <- function(...) trxContrastsTable(c(...))

# ---- commit 1: R-04, the rank test needs exactly +1 and -1 ---------------------------------------------------------------------
test_that("R-04: the rank test is refused unless the two coefficients are exactly +1 and -1, with a named reason", {
    if (!kit426Has("trxDaRankTestRefusals", "trxDaContrastWeights")) return()
    twenty <- c(A = 20L, B = 20L)
    for (expression in c("groupA + groupB", "2*groupA - groupB", "(groupA - groupB)/2")) {
        lines <- trxDaRankTestRefusals(twenty, kit426Entries(paste("X =", expression)), "~ 0 + group")
        expect_length(lines, 1L)
        expect_match(lines, "not a plain difference between two groups", fixed = TRUE, info = expression)
    }
    expect_length(trxDaRankTestRefusals(twenty, kit426Entries("BvsA = groupB - groupA"), "~ 0 + group"), 0L)
    expect_length(trxDaRankTestRefusals(twenty, kit426Entries("AvsB = groupA - groupB"), "~ 0 + group"), 0L)
    # a contrast of three groups keeps KIT-407's one reason (R10)
    three <- trxDaRankTestRefusals(c(A = 20L, B = 20L, C = 20L), kit426Entries("AvsBC = groupA - (groupB + groupC)/2"), "~ 0 + group")
    expect_match(three, "exactly two groups", fixed = TRUE)
    expect_false(grepl("plain difference", three, fixed = TRUE))
})

test_that("R-04: the contrast groupB - groupA is run by the rank test and its fold change is B minus A", {
    if (!kit426Has("trxDaContrastWeights")) return()
    expect_identical(trxDaContrastWeights("groupB - groupA", c("A", "B")), c(A = -1, B = 1))
    set.seed(4261L)
    counts <- matrix(stats::rnbinom(100L * 16L, mu = 100, size = 10), 100L, 16L,
        dimnames = list(sprintf("G%03d", 1:100), sprintf("run_%02d", 1:16)))
    counts[1:5, 9:16] <- counts[1:5, 9:16] * 4L
    pdata <- data.frame(Run = colnames(counts), group = factor(rep(c("A", "B"), each = 8L)), row.names = colnames(counts))
    entry <- "BvsA = groupB - groupA"
    table <- trxDaApply(trxDaFit(counts, pdata, "~ 0 + group", da_test = "wilcoxon"), entry)$results[[entry]]$top_table
    expect_gt(table["G001", "logFC"], 1)
})
