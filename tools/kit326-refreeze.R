# KIT-326 one-off: re-dump every gui-entry lane on the runner (MULTISCHOLAR_GUI_ENTRY_FREEZE=1), copied to kit326-out/.
Sys.setenv(MULTISCHOLAR_GUI_ENTRY_FREEZE = "1")
pkgload::load_all(".", export_all = TRUE, helpers = TRUE, quiet = TRUE)
dir.create("kit326-out", showWarnings = FALSE)
for (f in Sys.glob("tests/testthat/test-gui-entry-*.R")) testthat::test_file(f, stop_on_failure = FALSE)
file.copy(Sys.glob("tests/testdata/gui-entry/*.json"), "kit326-out", overwrite = TRUE)
