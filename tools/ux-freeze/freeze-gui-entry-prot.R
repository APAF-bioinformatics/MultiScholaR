# Throwaway: regenerates the five proteomics GUI-entry oracles into frz-out/ (never committed to the fix branch).
out <- file.path(getwd(), "frz-out")
dir.create(out, showWarnings = FALSE)
Sys.setenv(MULTISCHOLAR_GUI_ENTRY_FREEZE = "1", MULTISCHOLAR_GUI_ENTRY_ORACLE_DIR = out, NOT_CRAN = "true")
pkgload::load_all(".", export_all = TRUE, helpers = TRUE, quiet = TRUE)
res <- testthat::test_file("tests/testthat/test-gui-entry-proteomics.R", stop_on_failure = FALSE, reporter = "summary")
print(list(files = list.files(out)))
