# KIT-441 IA441-01 instrument (run-tests script; not part of the shipped change). Usage: Rscript ia01.R <leg>
#   leg1: the switch mocked FALSE (the base behaviour); leg2: unmocked, MULTISCHOLAR_KIT105_W1_DUMP set.
# Both legs run tests/testthat/test-omic-norm-module.R and record the text of every ruvDiagnosticsAssayTags() call.
leg <- commandArgs(trailingOnly = TRUE)[[1L]]
out <- file.path("kit441-ia01-out", leg)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
out <- normalizePath(out)  # test_file() changes the working directory: absolute paths only
suppressMessages(pkgload::load_all(".", quiet = TRUE, export_all = TRUE, helpers = TRUE))
ns <- asNamespace("MultiScholaR")
replace <- function(name, value) { unlockBinding(name, ns); assign(name, value, envir = ns) }
if (identical(leg, "leg1")) replace("omicGuiRuvBatchOptionsEnabled", function() FALSE)
if (identical(leg, "leg2")) Sys.setenv(MULTISCHOLAR_KIT105_W1_DUMP = file.path(out, "dump.R"))
original <- get("ruvDiagnosticsAssayTags", ns)
calls <- new.env(); calls$n <- 0L
replace("ruvDiagnosticsAssayTags", function(...) {
    result <- original(...)
    calls$n <- calls$n + 1L
    text <- tryCatch(gsub("[[:space:]]+", " ", gsub("<[^>]+>", " ", as.character(result))), error = function(e) "<unreadable>")
    cat(sprintf("[call %d] %s\n", calls$n, text), file = file.path(out, "diag-text.txt"), append = TRUE)
    result
})
reporter <- testthat::ListReporter$new()
testthat::test_file("tests/testthat/test-omic-norm-module.R", reporter = reporter, stop_on_failure = FALSE)
df <- as.data.frame(reporter$get_results())
cat(sprintf("passed %d failed %d errors %d skipped %d\n", sum(df$passed), sum(df$failed), sum(df$error), sum(df$skipped)),
    file = file.path(out, "counts.txt"))
for (result in reporter$get_results()) for (r in result$results) if (inherits(r, c("expectation_failure", "expectation_error")))
    cat(result$test, "|", substr(gsub("\n", " ", conditionMessage(r)), 1, 300), "\n", file = file.path(out, "failures.txt"), append = TRUE)
