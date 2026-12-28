# Test tooling only (verification branches): for each frozen-record test file, keep the text of everything the file
# hashes, so that a changed hash can be read as a difference and not only counted. One process per file.
files <- c("omic-da-module", "omic-qc-module", "omics-summary-core", "trx-norm-module", "omic-summary-module",
    "prot-norm-core", "trx-publication", "workflow-trx-declarations", "omic-enrich-module", "workflow-ui-shared",
    "omic-norm-module", "omic-design-module", "prot-04b-design-server-shared", "applets-direct-shared",
    "workflow-omics-binding-steps", "gui-entry-proteomics")
args <- commandArgs(trailingOnly = TRUE)
out <- file.path(getwd(), "digest-dump")
dir.create(out, showWarnings = FALSE)
if (!length(args)) {
    for (f in files) {
        status <- system2("Rscript", c("tests/testthat/ux-layout-digest-dump.R", f), env = "NOT_CRAN=true", timeout = 2400)
        cat("dumped", f, "exit", status, "\n")
    }
    quit(status = 0)
}
file <- args[[1L]]
suppressMessages(pkgload::load_all(".", quiet = TRUE, export_all = TRUE, helpers = TRUE))
library(testthat)
store <- new.env()
store$test <- ""
store$order <- list()
store$text <- new.env()
render <- function(x, depth = 0L) {
    if (depth > 12L) return("<deep>")
    if (is.function(x)) return(deparse(x))
    if (is.environment(x)) return("<environment>")
    if (is.character(x)) {
        lines <- unlist(strsplit(paste0(x, ""), "\n", fixed = TRUE))
        return(c(if (!is.null(names(x))) paste("names:", names(x)), lines))
    }
    if (is.raw(x)) return(paste("<raw", length(x), ">"))
    if (is.list(x)) {
        keys <- if (is.null(names(x))) seq_along(x) else names(x)
        x <- unclass(x)
        return(unlist(lapply(seq_along(x), function(i) c(paste0(strrep(".", depth), "$", keys[[i]]), render(x[[i]], depth + 1L)))))
    }
    tryCatch(deparse(x, control = "all"), error = function(e) "<unprintable>")
}
real <- digest::digest
wrapper <- function(...) {
    value <- real(...)
    given <- list(...)
    arguments <- as.list(match.call(real, as.call(c(quote(digest), given))))[-1L]
    text <- tryCatch({
        if (!is.null(arguments$file) && is.character(arguments$file)) {
            suppressWarnings(readLines(arguments$file, n = 5000L))
        } else {
            object <- arguments$object
            if (is.raw(object) && isFALSE(arguments$serialize)) object <- tryCatch(unserialize(object), error = function(e) object)
            render(object)
        }
    }, error = function(e) paste("<not rendered:", conditionMessage(e), ">"))
    if (is.character(value) && length(value) == 1L) {
        store$order[[length(store$order) + 1L]] <- c(store$test, value)
        assign(value, utils::head(text, 20000L), envir = store$text)
    }
    value
}
unlockBinding("digest", asNamespace("digest"))
assign("digest", wrapper, envir = asNamespace("digest"))
Current <- R6::R6Class("Current", inherit = testthat::Reporter, public = list(
    start_test = function(context, test) store$test <- test))
reporter <- testthat::MultiReporter$new(list(testthat::SummaryReporter$new(), Current$new()))
tryCatch(testthat::test_file(file.path("tests/testthat", paste0("test-", file, ".R")), reporter = reporter,
    stop_on_failure = FALSE), error = function(e) cat("error:", conditionMessage(e), "\n"))
saveRDS(list(order = store$order, text = as.list(store$text)), file.path(out, paste0(file, ".rds")))
cat("hashes", length(store$order), "\n")
