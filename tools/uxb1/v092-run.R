# Installs v0.9.2 and runs one of the earlier-version journeys against it, in a child process (run-tests script).
# Arguments: the journey (`n12`: test-e2e-ux-fix2-designio-i-n12.R; `v092`: ...-i-v092.R), the lanes, and for n12 the
# cases, comma separated. The status is not zero unless every test ran and passed. Lines printed are the journey's own;
# each session with the old app starts with `UXB1 ... OLD APP:`, what that app process says it loaded.
args <- commandArgs(TRUE)
journey <- args[[1L]]
lanes <- args[[2L]]
cases <- if (length(args) > 2L) args[[3L]] else ""
expected <- length(strsplit(lanes, ",")[[1L]]) * max(1L, length(strsplit(cases, ",")[[1L]]))
commit <- "d53c93f670e247c435d436c92368bb0b0b5abfb5"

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
run("git", c("worktree", "add", "--detach", tree, commit))
home <- setwd(tree)
if (file.exists("src/build_dia_rsum.R") && !file.exists("inst/duckdb/linux_amd64/manifest.rds")) {
  run("Rscript", c("--vanilla", "src/build_dia_rsum.R"))
}
run("R", c("CMD", "INSTALL", "--no-docs", "--no-multiarch", "-l", lib, "."))
setwd(home)
# an installed package does not record its commit: it is written inside the installed package, where the app process
# reads it from whichever package it loaded
writeLines(commit, file.path(lib, "MultiScholaR", "E2E_COMMIT"))
Sys.setenv(UXB1_OLD_LIB = lib, UXB1_LANES = lanes, NOT_CRAN = "true")
if (nzchar(cases)) Sys.setenv(UXB1_CASES = cases)
child <- tempfile(fileext = ".R")
# counted from every expectation: testthat's data frame marks an error only when it is a test's last result, so a warning
# raised after it (while the test cleans up) hid it, and this script ended with status 0
writeLines(c("suppressMessages(pkgload::load_all('.', export_all = TRUE, helpers = TRUE))",
  "source('tests/testthat/ux-layout-run-check.R')",
  sprintf(paste0("ran <- uxRunCounts(testthat::test_file('tests/testthat/test-e2e-ux-fix2-designio-i-%s.R',",
    " reporter = 'summary', stop_on_failure = FALSE))"), journey),
  paste0("cat('v092 tests', nrow(ran), 'passed', sum(ran$passed), 'failed', sum(ran$failed), 'errors', ",
    "sum(ran$errors), 'skipped', sum(ran$skipped), '\\n')"),
  sprintf("stopifnot(nrow(ran) == %dL, !sum(ran$skipped, ran$failed, ran$errors), all(ran$passed > 0L))", expected)),
  child)
status <- system2("Rscript", c("--vanilla", child), stdout = log, stderr = log)
show("UXB1|TRACE|^v092|Failure|^Error|Error \\(|Failure \\(|Expected|actual|expected|the old app|^  ")
stopifnot(status == 0L)
