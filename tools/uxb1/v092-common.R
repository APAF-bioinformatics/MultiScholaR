# Installs v0.9.2, runs one app test file against it in a child process and prints only the lines of its own.
uxbV092 <- function(file, lanes, expected) {
  lib <- file.path(Sys.getenv("RUNNER_TEMP", "/tmp"), "lib092")
  tree <- file.path(Sys.getenv("RUNNER_TEMP", "/tmp"), "msr092")
  log <- tempfile()
  dir.create(lib, showWarnings = FALSE)
  show <- function(pattern) {
    lines <- readLines(log, warn = FALSE)
    lines <- lines[grepl(pattern, lines) & !grepl("c_compiler", lines, fixed = TRUE)]
    cat(substr(lines, 1L, 1500L), sep = "\n")
  }
  run <- function(command, args) {
    if (system2(command, args, stdout = log, stderr = log) != 0L) {
      show("(?i)error|fail")
      stop("failed: ", command)
    }
  }
  run("git", c("worktree", "add", "--detach", tree, "d53c93f670e247c435d436c92368bb0b0b5abfb5"))
  home <- setwd(tree)
  if (file.exists("src/build_dia_rsum.R") && !file.exists("inst/duckdb/linux_amd64/manifest.rds")) {
    run("Rscript", c("--vanilla", "src/build_dia_rsum.R"))
  }
  run("R", c("CMD", "INSTALL", "--no-docs", "--no-multiarch", "-l", lib, "."))
  setwd(home)
  Sys.setenv(UXB1_OLD_LIB = lib, UXB1_LANES = lanes, NOT_CRAN = "true")
  child <- tempfile(fileext = ".R")
  writeLines(c("suppressMessages(pkgload::load_all('.', export_all = TRUE, helpers = TRUE))",
    sprintf("ran <- as.data.frame(testthat::test_file('%s', reporter = 'summary', stop_on_failure = FALSE))", file),
    "cat('v092 tests', nrow(ran), 'failed', sum(ran$failed), 'errors', sum(ran$error), 'skipped', sum(ran$skipped), 'expectations', sum(ran$nb), '\\n')",
    sprintf("stopifnot(nrow(ran) == %dL, !any(ran$skipped), !any(ran$error), sum(ran$failed) == 0L, all(ran$nb > 0L))", expected)),
    child)
  status <- system2("Rscript", c("--vanilla", child), stdout = log, stderr = log)
  show("UXB1|TRACE|^v092|Failure|^Error|Error \\(|Failure \\(|Expected|actual|expected|^  ")
  stopifnot(status == 0L)
}
