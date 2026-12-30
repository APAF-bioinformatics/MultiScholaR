# Runs the lipid normalisation twice with the worker (ux-layout-lipid-norm-twice-journeys.R) against the installed package
# (run-tests script): the worker refuses to run from a source tree. Pictures go to ux-lipid-twice-shots/ (script `out`).
# A failed expectation fails the script.
Sys.setenv(NOT_CRAN = "true", MULTISCHOLAR_E2E_INSTALLED = "1", MULTISCHOLAR_E2E_RUV_PANEL = "1",
    MULTISCHOLAR_SCREENS_DIR = file.path(getwd(), "ux-lipid-twice-shots"))
library(testthat)
result <- testthat::test_file("tests/testthat/ux-layout-lipid-norm-twice-journeys.R", package = "MultiScholaR",
    load_package = "installed", reporter = "summary", stop_on_failure = FALSE)
source(file.path("tests", "testthat", "ux-layout-run-check.R"))
uxRunEnd(result)
