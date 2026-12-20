# One-off: re-dump the five proteomics gui-entry oracles on the runner (MULTISCHOLAR_GUI_ENTRY_FREEZE=1), copied to fixgui-out/.
Sys.setenv(MULTISCHOLAR_GUI_ENTRY_FREEZE = "1")
pkgload::load_all(".", export_all = TRUE, helpers = TRUE, quiet = TRUE)
dir.create("fixgui-out", showWarnings = FALSE)
testthat::test_file("tests/testthat/test-gui-entry-proteomics.R", stop_on_failure = FALSE)
file.copy(file.path("tests/testdata/gui-entry", paste0(c("prot_dia", "prot_dia_limpa", "prot_lfq", "prot_lfq_fragpipe", "prot_tmt"), ".json")), "fixgui-out", overwrite = TRUE)
