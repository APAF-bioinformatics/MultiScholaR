# One-off: re-dump the prot_dia and prot_dia_limpa gui-entry oracles on the runner (MULTISCHOLAR_GUI_ENTRY_FREEZE=1), copied to fixgui-out/.
Sys.setenv(MULTISCHOLAR_GUI_ENTRY_FREEZE = "1")
pkgload::load_all(".", export_all = TRUE, helpers = TRUE, quiet = TRUE)
dir.create("fixgui-out", showWarnings = FALSE)
testthat::test_file("tests/testthat/test-gui-entry-proteomics.R", stop_on_failure = FALSE)
file.copy(file.path("tests/testdata/gui-entry", c("prot_dia.json", "prot_dia_limpa.json")), "fixgui-out", overwrite = TRUE)
