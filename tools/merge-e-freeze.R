# One-off: re-freeze the ten gui-entry oracles on the runner (MULTISCHOLAR_GUI_ENTRY_FREEZE=1); copies the JSONs to merge-e-freeze/.
Sys.setenv(MULTISCHOLAR_GUI_ENTRY_FREEZE = "1")
pkg <- normalizePath(".")
out <- file.path(pkg, "merge-e-freeze")
dir.create(out, showWarnings = FALSE)
suppressMessages(pkgload::load_all(pkg, quiet = TRUE, export_all = TRUE, helpers = TRUE))
for (f in c("lipidomics", "metabolomics", "proteomics", "transcriptomics")) {
  testthat::test_file(file.path(pkg, sprintf("tests/testthat/test-gui-entry-%s.R", f)), reporter = testthat::SummaryReporter$new(),
    stop_on_failure = FALSE)
}
file.copy(list.files(file.path(pkg, "tests/testdata/gui-entry"), pattern = "\\.json$", full.names = TRUE), out, overwrite = TRUE)
cat("copied:", length(list.files(out)), "\n")
