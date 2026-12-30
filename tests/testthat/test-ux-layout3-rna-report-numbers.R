library(testthat)

# P-10: the RNA report never shows a very small FDR or setting as 0. The template's own lines are run on a made-up
# table. Synthetic data only.

rmd <- function() {
    file <- system.file("reports", "transcriptomics", "transcriptomics_report.rmd", package = "MultiScholaR")
    if (!nzchar(file)) file <- testthat::test_path("..", "..", "inst", "reports", "transcriptomics", "transcriptomics_report.rmd")
    readLines(file)
}

test_that("P-10: the top genes table and a small setting keep their size", {
    lines <- rmd()
    start <- grep("^```[{]r top-genes", lines)
    end <- start + which(lines[-seq_len(start)] == "```")[[1L]]
    first <- grep("^small_text <- function", lines)
    env <- new.env(parent = globalenv())
    eval(parse(text = lines[first:grep("^value <- function", lines)]), env)
    file <- withr::local_tempfile(fileext = ".tsv")
    utils::write.table(data.frame(comparison = "B_vs_A", regulation = "up", GeneID = c("g1", "g2", "g3"),
        DisplaySymbol = c("a", "b", "c"), logFC = c(2.123456, -1, 1), FDR = c(2.0987e-12, 0.012345, 0)),
        file, sep = "\t", quote = FALSE, row.names = FALSE)
    before <- readLines(file)
    env$summary_file <- function(...) file
    env$no_record <- FALSE
    env$fdr_threshold <- 0.00001
    table <- paste(eval(parse(text = lines[(start + 1L):(end - 1L)]), env), collapse = "\n")
    expect_match(table, "2.1e-12", fixed = TRUE)
    expect_match(table, "0.0123", fixed = TRUE)
    expect_match(table, "< 2.2e-308", fixed = TRUE)
    expect_match(table, "2.1235", fixed = TRUE)
    expect_match(table, "FDR (BH) < 1e-05", fixed = TRUE)
    expect_identical(env$value(0.05), "0.05")
    expect_identical(env$value(0), "0")
    expect_identical(env$value(NULL), "not recorded")
    expect_identical(readLines(file), before)
})
