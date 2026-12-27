# AUDIT PROBE (never merged). The split files one after another in ONE process, in reverse order, on one set of helpers.
suppressMessages(pkgload::load_all(".", quiet = TRUE, export_all = TRUE, helpers = FALSE))
home <- normalizePath("tests/testthat"); shared <- new.env(parent = asNamespace("MultiScholaR"))
testthat::source_test_helpers(home, env = shared)
print_env <- function() {
  names <- grep("^(line[A-Z]|intRec)", ls(shared), value = TRUE)
  vapply(names, function(n) digest::digest(if (is.function(shared[[n]])) deparse(shared[[n]]) else shared[[n]]), "")
}
before <- print_env(); all_before <- ls(shared, all.names = TRUE); cat("AUDIT helper objects:", length(before), "\n")
files <- c("test-integration-record-page.R", "test-integration-record-report.R", "test-integration-record-replay.R", "test-integration-record.R",
  "test-ux-fix2-record-line-diagnostics.R", "test-ux-fix2-record-line-prot-trx.R", "test-ux-fix2-record-line-metab.R", "test-ux-fix2-record-line.R")
total <- 0L
for (f in files) {
  t0 <- Sys.time()
  r <- tryCatch(as.data.frame(testthat::test_file(file.path(home, f), reporter = testthat::SilentReporter$new(), env = new.env(parent = shared),
    load_helpers = FALSE, stop_on_failure = FALSE)), error = function(e) { cat("AUDIT", f, "ERROR", conditionMessage(e), "\n"); NULL })
  if (is.null(r)) next
  total <- total + sum(r$passed)
  cat("AUDIT", f, "passed", sum(r$passed), "failed", sum(r$failed), "errors", sum(r$error), "skipped", sum(r$skipped), "seconds",
    round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), "| helper objects unchanged:", identical(before, print_env()),
    "| new objects beside the helpers:", paste(setdiff(ls(shared, all.names = TRUE), all_before), collapse = ","), "\n")
  bad <- r[r$failed > 0 | r$error, , drop = FALSE]; if (nrow(bad)) cat(paste("     ", bad$test), sep = "\n")
}
cat("AUDIT total passed", total, "\n")
