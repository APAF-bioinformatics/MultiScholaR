# Test files against the installed package. Usage: run.R <repository> <test tools library> <test file>...
a <- commandArgs(TRUE)
.libPaths(c(.libPaths(), a[[2L]]))
Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep), NOT_CRAN = "true")
cat("UXSPACES session tempdir:", tempdir(), "\n")
setwd(a[[1L]])
filter <- paste0("^(", paste(sub("^test-(.*)[.]R$", "\\1", a[-(1:2)]), collapse = "|"), ")$")
results <- testthat::test_dir("tests/testthat", filter = filter, package = "MultiScholaR", load_package = "installed",
    reporter = "summary", stop_on_failure = FALSE)
for (x in results) for (e in x$results) if (inherits(e, c("expectation_failure", "expectation_error", "expectation_skip")))
    cat("UXSPACES-NOTE", class(e)[1L], "::", x$file, "::", x$test, "::", substr(gsub("\\s+", " ", conditionMessage(e)), 1, 700), "\n")
table <- as.data.frame(results)
for (f in unique(table$file)) { t <- table[table$file == f, ]
    cat(sprintf("UXSPACES-RESULT %s %s: passed %d failed %d skipped %d error %d\n", Sys.info()[["sysname"]], f,
        sum(t$passed), sum(t$failed), sum(t$skipped), sum(t$error))) }
quit(status = as.integer(sum(table$failed) + sum(table$error) > 0))
