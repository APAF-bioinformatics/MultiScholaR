# KIT-326 one-off: refreeze the metab and lipid gui-entry oracles on the runner, copy them to kit326-out/.
Sys.setenv(MULTISCHOLAR_GUI_ENTRY_FREEZE = "1")
pkgload::load_all(".", export_all = TRUE, helpers = TRUE, quiet = TRUE)
dir.create("kit326-out", showWarnings = FALSE)
for (f in c("test-gui-entry-metabolomics.R", "test-gui-entry-lipidomics.R")) {
    testthat::test_file(file.path("tests", "testthat", f), stop_on_failure = FALSE)
}
file.copy(Sys.glob("tests/testdata/gui-entry/*.json"), "kit326-out", overwrite = TRUE)
