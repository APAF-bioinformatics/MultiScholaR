# KIT-418 / b2 merge: re-freeze the DA tables of the KIT-073 declarations fixture after KIT-434 (replicate averaging,
# VAL-988/VAL-1040), on the runner, and check the new fixture with the test that reads it.
# Writes <out>/kit073-omics-declarations-frozen.rds (the old fixture with the lipidomics and metabolomics DA tables replaced by
# the head's), <out>/field-diff.txt (per table: which columns changed; the logFC and AveExpr values compared as sorted sets,
# since the row order follows the statistics) and <out>/verify.txt (the declarations test run against the new fixture).
# Usage: Rscript docs/qa/workflow-execution/kit/kit-418/b2-refreeze-kit073.R <out dir>   (from the package root)
args <- commandArgs(TRUE)
out <- if (length(args)) args[[1L]] else "b2-refreeze-out"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
suppressMessages(pkgload::load_all(".", quiet = TRUE, export_all = TRUE, helpers = TRUE))
library(testthat)
fixture <- file.path("tests", "testthat", "fixtures", "kit073-omics-declarations-frozen.rds")
frozen <- readRDS(fixture)
root <- tempfile("kit073-refreeze-")
dir.create(root)
current <- suppressWarnings(suppressMessages(omicsDeclarationsDump(root)))
stripEstimateStatus <- function(x) { # as the test does (KIT-326)
  if (is.data.frame(x)) {
    x$estimate_status <- NULL
    x
  } else if (is.list(x)) lapply(x, stripEstimateStatus) else x
}
describe <- function(old, new, path) {
  if (identical(old, new)) return(sprintf("%s: identical", path))
  if (is.data.frame(old) && is.data.frame(new)) {
    if (!identical(names(old), names(new))) {
      return(sprintf("%s: columns differ (old: %s; new: %s)", path, paste(names(old), collapse = ","), paste(names(new), collapse = ",")))
    }
    changed <- names(old)[!vapply(names(old), function(n) identical(old[[n]], new[[n]]), NA)]
    sets <- vapply(intersect(c("logFC", "AveExpr"), names(old)),
      function(n) identical(sort(old[[n]]), sort(new[[n]])), NA)
    return(c(sprintf("%s: %d rows x %d columns; columns changed (same row position): %s; unchanged: %s", path, nrow(old),
        ncol(old), paste(changed, collapse = ", "), paste(setdiff(names(old), changed), collapse = ", ")),
      sprintf("%s: values as sorted sets identical: %s", path, paste(names(sets), sets, sep = " = ", collapse = ", "))))
  }
  if (is.list(old) && is.list(new) && identical(names(old), names(new))) {
    labels <- if (is.null(names(old))) seq_along(old) else names(old)
    return(unlist(lapply(seq_along(old), function(i) describe(old[[i]], new[[i]], paste0(path, "$", labels[[i]])))))
  }
  sprintf("%s: differs (%s vs %s)", path, class(old)[[1L]], class(new)[[1L]])
}
new <- frozen
lines <- character()
for (omic in c("lipidomics", "metabolomics")) {
  products <- setdiff(names(frozen[[omic]]$da$results), "contrasts_results")
  now <- stripEstimateStatus(current[[omic]]$da$results[products])
  lines <- c(lines, describe(frozen[[omic]]$da$results[products], now, omic))
  new[[omic]]$da$results[products] <- now
}
writeLines(lines, file.path(out, "field-diff.txt"))
saveRDS(new, file.path(out, basename(fixture)))
file.copy(file.path(out, basename(fixture)), fixture, overwrite = TRUE)
reporter <- testthat::ListReporter$new()
outcome <- tryCatch({
  testthat::test_file(file.path("tests", "testthat", "test-workflow-omics-declarations.R"), reporter = reporter, stop_on_failure = FALSE)
  "completed"
}, error = function(e) conditionMessage(e))
df <- as.data.frame(reporter$get_results())
writeLines(c(sprintf("declarations test against the new fixture (%s): passed %d, failed %d, errors %d, skipped %d", outcome,
  sum(df$passed), sum(df$failed), sum(df$error), sum(df$skipped))), file.path(out, "verify.txt"))
