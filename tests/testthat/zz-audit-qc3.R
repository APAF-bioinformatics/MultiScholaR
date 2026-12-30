# Audit: the browser checks of test-e2e-audit-qc3.R on the installed package.
out <- file.path(getwd(), "layout-screens"); dir.create(out, showWarnings = FALSE)
env <- c(paste0("MULTISCHOLAR_SCREENS_DIR=", out), "NOT_CRAN=true", "MULTISCHOLAR_E2E_INSTALLED=1")
cat("tree", system2("git", c("rev-parse", "HEAD"), stdout = TRUE), "\n")
file <- tempfile(fileext = ".R")
writeLines(paste0("library(testthat); library(MultiScholaR); cat('package from', find.package('MultiScholaR'), '\\n');",
  "r <- testthat::test_local('.', filter = 'e2e-audit-qc3', load_package = 'installed', stop_on_failure = FALSE, reporter = 'summary');",
  "print(as.data.frame(r)[c('test', 'nb', 'failed', 'skipped', 'error')])"), file)
quit(status = system2("Rscript", file, env = env))
