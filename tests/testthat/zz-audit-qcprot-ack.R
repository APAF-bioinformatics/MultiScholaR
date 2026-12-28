# Audit: the acknowledgement probe on this commit (argument "head") or on the layout's base, installed beside it ("base").
a <- commandArgs(TRUE)
out <- file.path(getwd(), "layout-screens"); dir.create(out, showWarnings = FALSE)
env <- c(paste0("MULTISCHOLAR_SCREENS_DIR=", out), "NOT_CRAN=true", "MULTISCHOLAR_E2E_INSTALLED=1", paste0("AUDIT_SIDE=", a[[1]]),
  paste0("AUDIT_SCREENS_FILE=", normalizePath("tests/testthat/test-e2e-ux-layout-screens-qcprot.R")))
tree <- getwd()
if (a[[1]] == "base") {
  tree <- file.path(tempdir(), "base"); lib <- file.path(tempdir(), "base-lib"); dir.create(lib)
  stopifnot(system2("git", c("worktree", "add", "--detach", tree, a[[2]])) == 0L)
  file.copy("tests/testthat/test-e2e-audit-ack.R", file.path(tree, "tests/testthat"))
  if (file.exists("inst/duckdb")) file.copy("inst/duckdb", file.path(tree, "inst"), recursive = TRUE, overwrite = FALSE)
  log <- file.path(tempdir(), "install.log")
  if (system2("R", c("CMD", "INSTALL", "--no-docs", "--no-multiarch", "-l", lib, tree), stdout = log, stderr = log) != 0L) {
    writeLines(utils::tail(readLines(log), 20)); quit(status = 1)
  }
  env <- c(env, paste0("R_LIBS=", paste(c(lib, Sys.getenv("R_LIBS"), .libPaths()), collapse = ":")))
}
cat("tree", tree, system2("git", c("-C", tree, "rev-parse", "HEAD"), stdout = TRUE), "\n")
code <- paste0("library(testthat); library(MultiScholaR); cat('package from', find.package('MultiScholaR'), '\\n');",
  "setwd('", tree, "'); r <- testthat::test_local('.', filter = 'e2e-audit-", if (a[[1]] == "head2") "ack2" else "ack$", "', load_package = 'installed', stop_on_failure = FALSE, reporter = 'summary');",
  "print(as.data.frame(r)[c('test', 'nb', 'failed', 'skipped', 'error')])")
file <- tempfile(fileext = ".R"); writeLines(code, file)
quit(status = system2("Rscript", file, env = env))
