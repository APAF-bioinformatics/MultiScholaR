# Throwaway: write the frozen captures of the enrichment tests as they are now (never merged).
out <- file.path(getwd(), "ux-out"); dir.create(file.path(out, "oracle"), recursive = TRUE, showWarnings = FALSE)
Sys.setenv(NOT_CRAN = "true")
suppressMessages(pkgload::load_all(".", export_all = TRUE, helpers = TRUE, quiet = TRUE))
Sys.setenv(MULTISCHOLAR_KIT107_W1_DUMP = file.path(out, "w1.R"))
print(as.data.frame(testthat::test_file("tests/testthat/test-omic-enrich-module.R", reporter = "summary", stop_on_failure = FALSE))[, c("test", "failed")])
Sys.unsetenv("MULTISCHOLAR_KIT107_W1_DUMP")
Sys.setenv(MULTISCHOLAR_GUI_ENTRY_ORACLE_DIR = file.path(out, "oracle"), MULTISCHOLAR_GUI_ENTRY_FREEZE = "1")
one <- "tests/testthat/test-zz-dump-prot-dia.R"
lines <- readLines("tests/testthat/test-gui-entry-proteomics.R")
writeLines(lines[seq_len(grep("^test_that", lines)[2L] - 1L)], one)
print(as.data.frame(testthat::test_file(one, reporter = "summary", stop_on_failure = FALSE))[, c("test", "failed")])
stopifnot(file.exists(file.path(out, "w1.R")), file.exists(file.path(out, "oracle", "prot_dia.json")))
