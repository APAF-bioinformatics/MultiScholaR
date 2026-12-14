# KIT-407 correction: dump the frozen oracles of the files the change moves (run on a runner; not merged).
# Usage: Rscript tools/kit407-dump.R <out dir relative to the package root>
out <- commandArgs(trailingOnly = TRUE)[[1L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
out <- normalizePath(out)
Sys.setenv(NOT_CRAN = "true", MULTISCHOLAR_KIT106_W1_DUMP = file.path(out, "da-module-dump.R"),
    MULTISCHOLAR_KIT108_W1_DUMP = file.path(out, "summary-dump.R"), MULTISCHOLAR_GUI_ENTRY_FREEZE = "1")
for (f in c("da-module-dump.R", "summary-dump.R")) if (file.exists(file.path(out, f))) file.remove(file.path(out, f))
suppressMessages(pkgload::load_all(".", quiet = TRUE, export_all = TRUE, helpers = TRUE))
for (file in c("test-omic-da-module.R", "test-omic-summary-module.R", "test-gui-entry-transcriptomics.R")) {
    cat("running", file, "\n")
    testthat::test_file(file.path("tests/testthat", file), reporter = "summary", stop_on_failure = FALSE)
}
file.copy("tests/testdata/gui-entry/trx_screen.json", file.path(out, "trx_screen.json"), overwrite = TRUE)
cat("done\n")
