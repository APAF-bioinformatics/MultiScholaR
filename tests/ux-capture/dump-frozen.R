# Throwaway: write the frozen proteomics gui-entry oracles as they are now (never merged).
out <- file.path(getwd(), "ux-out"); dir.create(file.path(out, "oracle"), recursive = TRUE, showWarnings = FALSE)
Sys.setenv(NOT_CRAN = "true")
suppressMessages(pkgload::load_all(".", export_all = TRUE, helpers = TRUE, quiet = TRUE))
Sys.setenv(MULTISCHOLAR_GUI_ENTRY_ORACLE_DIR = file.path(out, "oracle"), MULTISCHOLAR_GUI_ENTRY_FREEZE = "1")
print(as.data.frame(testthat::test_file("tests/testthat/test-gui-entry-proteomics.R", reporter = "summary", stop_on_failure = FALSE))[, c("test", "failed")])
stopifnot(file.exists(file.path(out, "oracle", "prot_tmt.json")))
