# Saves what the Summary server gives in every case of test-omic-summary-module.R (b) into summary-captures/
# (run-tests script), so that two commits can be compared field by field. The frozen record is not touched.
out <- file.path(getwd(), "summary-captures")
dir.create(out, showWarnings = FALSE)
Sys.setenv(NOT_CRAN = "true", UXL_CAPTURE_DIR = out)
library(testthat)
library(MultiScholaR)
body <- tempfile("test-uxl-capture-", tmpdir = file.path(getwd(), "tests", "testthat"), fileext = ".R")
writeLines(c(
    "source_env <- environment()",
    "for (e in parse(testthat::test_path('test-omic-summary-module.R'))) {",
    "    if (is.call(e) && identical(e[[1L]], as.name('<-'))) eval(e, source_env)",
    "}",
    "for (name in names(omicSummaryW1Frozen)) local({",
    "    case <- name",
    "    test_that(case, {",
    "        saveRDS(omicSummaryW1Case(case), file.path(Sys.getenv('UXL_CAPTURE_DIR'), paste0(case, '.rds')))",
    "        succeed()",
    "    })",
    "})"), body)
result <- testthat::test_file(body, load_package = "installed", package = "MultiScholaR", stop_on_failure = FALSE,
    reporter = "summary")
unlink(body)
print(as.data.frame(result)[c("test", "nb", "failed", "skipped", "error")])
source(file.path("tests", "testthat", "ux-layout-run-check.R"))
uxRunEnd(result)
