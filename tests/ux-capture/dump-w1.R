# Test tooling only: re-record the frozen values that are made by the tests' own dump switches, on this commit.
suppressMessages(pkgload::load_all(".", export_all = TRUE, helpers = TRUE, quiet = TRUE))
dir.create("ux-out", showWarnings = FALSE)
out <- normalizePath("ux-out")
Sys.setenv(MULTISCHOLAR_KIT110_W1_DUMP = file.path(out, "kit110.R"), MULTISCHOLAR_KIT108_W1_DUMP = file.path(out, "kit108.R"),
    MULTISCHOLAR_KIT106_W1_DUMP = file.path(out, "kit106.R"), MULTISCHOLAR_KIT111_W1_DUMP = file.path(out, "kit111.R"),
    MULTISCHOLAR_KIT112_W1_DUMP = file.path(out, "kit112.R"), MULTISCHOLAR_GUI_ENTRY_FREEZE = "1",
    MULTISCHOLAR_GUI_ENTRY_ORACLE_DIR = file.path(out, "gui-entry"))
dir.create(file.path(out, "gui-entry"), showWarnings = FALSE)
for (file in strsplit(Sys.getenv("DUMP_FILES"), ",")[[1L]]) {
    cat("=== ", file, "\n")
    try(testthat::test_file(file.path("tests/testthat", file), reporter = "summary", stop_on_failure = FALSE,
        load_package = "none"))
}
