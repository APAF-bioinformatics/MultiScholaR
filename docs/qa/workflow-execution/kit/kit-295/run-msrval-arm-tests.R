# KIT-295 run 3 (VAL-981): runs msrval's own test-arm-tables.R (the DA table readers) against the installed msrval. Usage (package root): Rscript <this> <out dir>
out <- commandArgs(trailingOnly = TRUE)[[1L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
source("docs/qa/workflow-execution/kit/kit-295/k295-lib.R")
k295Prelude()
tdir <- "docs/qa/workflow-execution/kit/kit-159/harness/msrval/tests/testthat"
res <- testthat::test_dir(tdir, filter = "arm-tables", package = "msrval", load_package = "installed", reporter = "silent", stop_on_failure = FALSE)
df <- as.data.frame(res)
fails <- character()
for (t in res) for (e in t$results) if (!inherits(e, c("expectation_success", "expectation_skip"))) fails <- c(fails, paste0(substr(t$test, 1L, 60L), " :: ", substr(gsub("[\r\n]+", " ", conditionMessage(e)), 1L, 600L)))
writeLines(fails, file.path(out, "failures.txt"))
utils::write.table(df[, intersect(c("test", "nb", "failed", "skipped", "error"), names(df))], file.path(out, "msrval-arm-tables.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("tests=%d expectations=%d failed=%d errors=%d\n", nrow(df), sum(df$nb), sum(df$failed), sum(df$error)))
