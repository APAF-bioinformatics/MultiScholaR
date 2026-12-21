# Re-freeze the five proteomics GUI-entry oracles on the runner after the protein QC tabs changed (the Accession Cleanup
# tab lost two unrendered boxes and the Protein Intensity Filter renders its two threshold lines). Run from the package root.
Sys.setenv(MULTISCHOLAR_GUI_ENTRY_FREEZE = "1")
pkg <- normalizePath(".")
out <- file.path(pkg, "gui-entry-freeze")
dir.create(out, showWarnings = FALSE)
suppressMessages(pkgload::load_all(pkg, quiet = TRUE, export_all = TRUE, helpers = TRUE))
testthat::test_file(file.path(pkg, "tests/testthat/test-gui-entry-proteomics.R"), reporter = testthat::SummaryReporter$new(),
  stop_on_failure = FALSE)
files <- list.files(file.path(pkg, "tests/testdata/gui-entry"), pattern = "^prot_.*\\.json$", full.names = TRUE)
file.copy(files, out, overwrite = TRUE)
cat("copied:", basename(files), "\n")
