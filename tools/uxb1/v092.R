lib <- file.path(Sys.getenv("RUNNER_TEMP", "/tmp"), "lib092")
tree <- file.path(Sys.getenv("RUNNER_TEMP", "/tmp"), "msr092")
dir.create(lib, showWarnings = FALSE)
run <- function(command, args) stopifnot(system2(command, args) == 0L)
run("git", c("worktree", "add", "--detach", tree, "d53c93f670e247c435d436c92368bb0b0b5abfb5"))
home <- setwd(tree)
if (file.exists("src/build_dia_rsum.R") && !file.exists("inst/duckdb/linux_amd64/manifest.rds")) {
  run("Rscript", c("--vanilla", "src/build_dia_rsum.R"))
}
run("R", c("CMD", "INSTALL", "--no-docs", "--no-multiarch", "-l", lib, "."))
setwd(home)
Sys.setenv(UXB1_OLD_LIB = lib, NOT_CRAN = "true")
suppressMessages(pkgload::load_all(".", export_all = TRUE, helpers = TRUE))
ran <- as.data.frame(testthat::test_file("tests/testthat/test-e2e-ux-fix2-designio-d-v092.R", reporter = "summary",
  stop_on_failure = TRUE))
cat("v092 tests", nrow(ran), "skipped", sum(ran$skipped), "expectations", sum(ran$nb), "\n")
stopifnot(nrow(ran) == 4L, !any(ran$skipped), all(ran$nb > 0L))
