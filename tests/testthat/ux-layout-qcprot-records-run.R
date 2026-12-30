# Writes each proteomics entry lane's record (state digests, histories, outputs) into layout-records/, so that a layout
# change can be compared with its base field by field (run-tests script).
out <- file.path(getwd(), "layout-records")
dir.create(out, showWarnings = FALSE)
Sys.setenv(MULTISCHOLAR_GUI_ENTRY_RECORD_DIR = out, NOT_CRAN = "true")
library(testthat)
result <- testthat::test_local(".", filter = "gui-entry-proteomics", load_package = "installed", stop_on_failure = FALSE,
    reporter = "summary")
print(as.data.frame(result)[c("test", "nb", "failed", "skipped", "error")])
source(file.path("tests", "testthat", "ux-layout-run-check.R"))
uxRunEnd(result)
