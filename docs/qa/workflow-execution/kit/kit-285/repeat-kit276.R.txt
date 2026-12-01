# KIT-285 proof of the kit276 T8f reading: Rscript packaging/verify/repeat-kit276.R <side label> <repeats>
# Runs only T8f of tests/testthat/test-kit276-ruv-superseded.R, each repeat in its own R process (the test is not edited),
# and prints the archive names in the source folder when the product's refresh is entered and left.
arguments <- commandArgs(trailingOnly = TRUE)
side <- arguments[[1L]]
repeats <- as.integer(arguments[[2L]])
file <- "tests/testthat/test-kit276-ruv-superseded.R"
lines <- readLines(file, warn = FALSE)
desc <- grep('^test_that\\("KIT-276 T8f', lines, value = TRUE)
desc <- sub('", \\{$', "", sub('^test_that\\("', "", desc))
stopifnot(length(desc) == 1L)
child <- file.path(tempdir(), "child.R")
writeLines(c(
    'suppressMessages(pkgload::load_all(".", quiet = TRUE, export_all = TRUE, helpers = TRUE))',
    'names_in <- function(dir) paste(sort(list.files(dir, pattern = "^filtered_session_.*[.]msdia[.]tar$")), collapse = " ")',
    'suppressMessages(trace("refreshDIANativeSummaryArchive", where = asNamespace("MultiScholaR"), print = FALSE,',
    '    tracer = quote(cat("ARCHIVES before refresh:", names_in(source_dir), "\\n")),',
    '    exit = quote(cat("ARCHIVES after refresh:", names_in(source_dir), "\\n"))))',
    'reporter <- testthat::ListReporter$new()',
    'args <- commandArgs(trailingOnly = TRUE)',
    'testthat::test_file(args[[1L]], desc = args[[2L]], reporter = reporter, stop_on_failure = FALSE)',
    'kinds <- unlist(lapply(reporter$get_results(), function(test) vapply(test$results, function(r) class(r)[[1L]], "")))',
    'cat(sprintf("RESULT passed %d failed %d error %d skipped %d\\n", sum(kinds == "expectation_success"),',
    '    sum(kinds == "expectation_failure"), sum(kinds == "expectation_error"), sum(kinds == "expectation_skip")))'), child)
for (rep in seq_len(repeats)) {
    cat(sprintf("REPEAT %s %d\n", side, rep))
    out <- system2(file.path(R.home("bin"), "Rscript"), c(child, shQuote(file), shQuote(desc)), stdout = TRUE, stderr = TRUE)
    cat(grep("^(ARCHIVES|RESULT|KIT-276 T8f refresh_text)|Failure|Error", out, value = TRUE), sep = "\n")
    cat(sprintf("REPEAT %s %d done: %s\n", side, rep, grep("^RESULT", out, value = TRUE)[1L]))
}
