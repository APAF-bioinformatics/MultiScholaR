# Audit tooling, never merged: a proteomics DIA journey with single presses. Rscript tools/audit-ex/journey.R <test file> <workers|inproc>
a <- commandArgs(TRUE); Sys.setenv(NOT_CRAN = "true")
pkgload::load_all(".", export_all = TRUE, helpers = TRUE, quiet = TRUE)
root <- getwd(); out <- file.path(root, "tools/audit-ex", paste0("out-", a[[2L]], "-", a[[1L]])); dir.create(out, recursive = TRUE, showWarnings = FALSE)
patched <- file.path("tests/testthat", paste0("test-audit-ex-", a[[2L]], "-", a[[1L]]))
body <- readLines(file.path("tests/testthat", a[[1L]]))
body <- sub("^( *)expect_length\\(matched, 1L\\)", "\\1.say('EXPECTED', name, '| matches:', length(matched), paste(matched, collapse = ' '))", body)
body <- sub("^( *)source_files <- list.files\\(paths\\$source_dir\\)", "\\1source_files <- list.files(paths$source_dir); .say('SOURCE FOLDER:', paste(source_files, collapse = ' | '))", body)
stopifnot(!grepl("limpa", a[[1L]]) || any(grepl("'EXPECTED'", body)))
end <- max(grep("e2e_assert_no_error_notifications\\(driver\\)", body)); body[end] <- "    .epilogue(driver, project_root, case_id, paths)"
writeLines(c(sprintf("AUDIT_OUT <- %s; AUDIT_ROOT <- %s; AUDIT_MODE <- %s; source(%s, local = TRUE)", deparse(out), deparse(root), deparse(a[[2L]]),
  deparse(file.path(root, "tools/audit-ex/wrap.R"))), body), patched)
r <- as.data.frame(testthat::test_file(patched, reporter = "summary", stop_on_failure = FALSE))
print(r[, c("nb", "failed", "error", "skipped")])
