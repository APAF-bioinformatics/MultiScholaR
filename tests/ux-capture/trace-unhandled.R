# Test tooling only: the call and trace of the errors the trx journeys record as unhandled.
suppressMessages(pkgload::load_all(".", export_all = TRUE, helpers = TRUE, quiet = TRUE))
dir.create("ux-out", showWarnings = FALSE)
out <- normalizePath("ux-out")
setwd("tests/testthat")
source_text <- readLines("test-omic-da-module.R")
hit <- grep("session$onUnhandledError(", source_text, fixed = TRUE)[[1L]]
source_text[[hit]] <- sub("function(error) ", paste0("function(error) cat(\"UNHANDLED \", conditionMessage(error), \"\\n\", ",
    "paste(utils::capture.output(print(error$trace), print(conditionCall(error))), collapse = \"\\n\"), \"\\n\", file = \"",
    file.path(out, "trace.txt"), "\", append = TRUE, sep = \"\") -> ignored, then <- function(error) "), source_text[[hit]], fixed = TRUE)
source_text[[hit]] <- paste0("            session$onUnhandledError(function(error) { cat(\"UNHANDLED \", conditionMessage(error), \"\\n\", ",
    "paste(utils::capture.output(print(error$trace), print(conditionCall(error))), collapse = \"\\n\"), \"\\n\", file = \"",
    file.path(out, "trace.txt"), "\", append = TRUE, sep = \"\"); acc$errors <- c(acc$errors, paste(\"<unhandled>\", conditionMessage(error))) })")
start <- grep("^test_that\\(", source_text)[[1L]]
keep <- source_text[seq_len(start - 1L)]
writeLines(c(keep, "test_that('trace', { expectOmicDaW1Case('trx_refusals') })"), "test-zz-trace.R")
options(shiny.fullstacktrace = TRUE)
invisible(testthat::test_file("test-zz-trace.R", reporter = "summary", stop_on_failure = FALSE))
