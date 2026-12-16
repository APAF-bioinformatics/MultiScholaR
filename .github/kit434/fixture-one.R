#!/usr/bin/env Rscript
# KIT-434 (F434-09): run one test file with a trace on limma::duplicateCorrelation that logs every real estimate.
# Usage: fixture-one.R test-file-path outdir
args <- commandArgs(TRUE); f <- args[[1]]; outdir <- args[[2]]
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
log_file <- file.path(outdir, paste0(basename(f), ".estimates.tsv"))
cat("file\ttest\tcaller\testimate\tn_blocks\tn_obs\n", file = log_file)
loadNamespace("limma")
.kit434_log <- function(res, block, calls) {
  cl <- vapply(calls, function(x) paste(deparse(x[[1L]])[1L], collapse = ""), "")
  test <- ""
  for (x in calls) if (identical(x[[1L]], quote(test_that))) { test <- tryCatch(as.character(x[[2L]])[1L], error = function(e) ""); break }
  keep <- grep("^(fit|run|differential|omic|prot|lipid|metab|moderate|compute|build|replay|dpc)", cl, ignore.case = TRUE, value = TRUE)
  cat(sprintf("%s\t%s\t%s\t%s\t%d\t%d\n", basename(f), gsub("[\t\n]", " ", test), paste(utils::tail(unique(keep), 4L), collapse = ">"),
    format(res$consensus.correlation, digits = 6), length(unique(block)), length(block)), file = log_file, append = TRUE)
}
suppressMessages(trace("duplicateCorrelation", where = asNamespace("limma"), print = FALSE,
  exit = quote(.kit434_log(returnValue(), block, sys.calls()))))
pkg <- "."
res <- tryCatch(testthat::test_file(f, reporter = "silent", stop_on_failure = FALSE, package = "MultiScholaR", load_package = "source"),
  error = function(e) { cat("TEST FILE ERROR:", conditionMessage(e), "\n"); NULL })
df <- if (is.null(res)) NULL else as.data.frame(res)
status <- if (is.null(df)) "error" else sprintf("tests %d failed %d skipped %d warning %d", nrow(df), sum(df$failed > 0 | df$error), sum(df$skipped), sum(df$warning))
if (!is.null(df) && any(df$failed > 0 | df$error)) {   # a failure: run the file again without the trace (D434-14: base failure or trace effect)
  suppressMessages(untrace("duplicateCorrelation", where = asNamespace("limma")))
  r2 <- tryCatch(as.data.frame(testthat::test_file(f, reporter = "silent", stop_on_failure = FALSE, package = "MultiScholaR", load_package = "source")), error = function(e) NULL)
  status <- paste(status, if (is.null(r2)) "| untraced rerun: error" else sprintf("| untraced rerun: failed %d", sum(r2$failed > 0 | r2$error)))
}
cat(sprintf("%s\t%s\n", basename(f), status), file = file.path(outdir, "status.tsv"), append = TRUE)
cat(basename(f), status, "\n")
