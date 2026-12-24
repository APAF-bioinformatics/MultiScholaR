# Temporary: writes the frozen captures of the named test files as they are on this commit. Not for merge.
args <- commandArgs(trailingOnly = TRUE)
out <- file.path(getwd(), "probe-out")
dir.create(out, showWarnings = FALSE)
Sys.setenv(NOT_CRAN = "true", MULTISCHOLAR_KIT106_W1_DUMP = file.path(out, "kit106.R"),
    MULTISCHOLAR_KIT107_W1_DUMP = file.path(out, "kit107.R"), MULTISCHOLAR_KIT108_W1_DUMP = file.path(out, "kit108.R"),
    MULTISCHOLAR_KIT112_W1_DUMP = file.path(out, "kit112.R"), MULTISCHOLAR_GUI_ENTRY_RECORD_DIR = file.path(out, "gui"),
    UX_DUMP_ERRORS = file.path(out, "errors.txt"))
if ("test-omic-summary-module.R" %in% args) {
    path <- file.path("tests", "testthat", "test-omic-summary-module.R")
    text <- readLines(path)
    old <- "session$onUnhandledError(function(error) acc$errors <- c(acc$errors, paste(\"<unhandled>\", conditionMessage(error))))"
    at <- grep(old, text, fixed = TRUE)
    stopifnot(length(at) == 1L)
    text[at] <- paste0("session$onUnhandledError(function(error) { acc$errors <- c(acc$errors, paste(\"<unhandled>\", conditionMessage(error))); ",
        "cat(conditionMessage(error), \"::\", paste(deparse(conditionCall(error)), collapse = \" \"), \"\\n\", file = Sys.getenv(\"UX_DUMP_ERRORS\"), append = TRUE) })")
    writeLines(text, path)
}
for (file in args) {
    code <- sprintf("testthat::test_file('tests/testthat/%s', package = 'MultiScholaR', load_package = 'installed', reporter = 'summary', stop_on_failure = FALSE)", file)
    system2(file.path(R.home("bin"), "Rscript"), c("-e", shQuote(code)), stdout = file.path(out, paste0(file, ".log")), stderr = file.path(out, paste0(file, ".log")))
    cat(file, "done\n")
}
