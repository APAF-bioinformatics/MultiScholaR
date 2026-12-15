# KIT-325: write the DA tab's and the saved DA clicks' frozen captures as R code (the dump switches of
# test-omic-da-module.R and test-workflow-saved-da.R), on the runner, into the uploaded directory.
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[[1L]] else "kit325-oracles"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
out <- normalizePath(out)
Sys.setenv(MULTISCHOLAR_KIT106_W1_DUMP = file.path(out, "kit106-w1-dump.R"),
    MULTISCHOLAR_KIT112_W1_DUMP = file.path(out, "kit112-w1-dump.R"))
pkgload::load_all(".", export_all = TRUE, helpers = TRUE, quiet = TRUE)
for (file in c("test-omic-da-module.R", "test-workflow-saved-da.R")) {
    result <- testthat::test_file(file.path("tests", "testthat", file), stop_on_failure = FALSE, reporter = "silent")
    cat(file, "failed expectations:", sum(vapply(result, function(r) sum(vapply(r$results, function(e)
        inherits(e, c("expectation_failure", "expectation_error")), NA)), 0)), "\n")
}
