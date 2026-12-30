# Writes the gui-entry records and their masked output texts into layout-records/ (run-tests script), so that two
# commits can be compared: the text may differ, the states and the written tables may not.
out <- file.path(getwd(), "layout-records")
dir.create(out, showWarnings = FALSE)
Sys.setenv(MULTISCHOLAR_GUI_ENTRY_RECORD_DIR = out, NOT_CRAN = "true")
library(testthat)
result <- testthat::test_local(".", filter = "^gui-entry-", load_package = "installed", stop_on_failure = FALSE,
    reporter = "summary")
print(as.data.frame(result)[c("test", "nb", "failed", "skipped", "error")])
source(file.path("tests", "testthat", "ux-layout-run-check.R"))
uxRunEnd(result)
