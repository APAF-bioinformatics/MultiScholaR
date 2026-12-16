# KIT-431: run the plain launcher's lifecycle tests (tests/testthat/test-workflow-execution-process.R, which holds the
# Windows job cases W1 to W5) or the declared measurement against the installed package, with the bundle's R.
#
# Usage: Rscript --vanilla run-windows-tests.R <repository root> <test tools library> <mode: tests|measure>
arguments <- commandArgs(trailingOnly = TRUE)
stopifnot(length(arguments) == 3L, arguments[[3L]] %in% c("tests", "measure", "diagnostic"))
root <- normalizePath(arguments[[1L]], winslash = "/")
.libPaths(c(.libPaths(), arguments[[2L]]))
# Workers and child controllers find the same libraries.
Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
ns <- asNamespace("MultiScholaR")
cat("MultiScholaR from", getNamespaceInfo(ns, "path"), "\n")
stopifnot(nzchar(system.file("R", "MultiScholaR.rdb", package = "MultiScholaR")))
# The clean environment has no NOT_CRAN, and the real-protocol cases skip on CRAN.
Sys.setenv(NOT_CRAN = "true")
measure <- identical(arguments[[3L]], "measure")
if (measure) Sys.setenv(KIT431_MEASURE = "1")
diagnostic <- identical(arguments[[3L]], "diagnostic")
if (diagnostic) Sys.setenv(KIT431_DIAG = "1")
setwd(root)
env <- new.env(parent = ns)
sys.source("tests/testthat/helper-workflow-checkpoint-fixtures.R", env)
results <- testthat::test_file("tests/testthat/test-workflow-execution-process.R", env = env, load_helpers = FALSE,
    reporter = "summary", stop_on_failure = FALSE,
    desc = if (measure) "M the declared step reports its peak commit (Windows) or its peak anonymous memory (Linux)" else
        if (diagnostic) "WD diagnostic: a child of the worker that waits for it, at 2 GiB, 1 GiB and 600 MiB" else NULL)
table <- as.data.frame(results)
if (!measure) print(table[, c("test", "nb", "passed", "failed", "skipped", "error", "real")], row.names = FALSE)
cat(sprintf("KIT-431 %s %s: passed %d failed %d skipped %d error %d\n", toupper(arguments[[3L]]), Sys.info()[["sysname"]],
    sum(table$passed), sum(table$failed), sum(table$skipped), sum(table$error)))
if (any(table$failed > 0 | table$error)) quit(status = 1L)
