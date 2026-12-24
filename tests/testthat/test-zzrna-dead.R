# After an export that failed on a file in the project folder: can the user go on?
test_that("failed export", {
  skip_if_no_e2e_browser(); root <- file.path(tempdir(), "zzdead"); dir.create(root); x <- zzData(file.path(root, "data"), per = 4L, tech = 1L, groups = c("ctl", "trt"), seed = 31L)
  zzRun("dead", { p <- zzPaths(root, "DeadOne"); d <- zzStart("DeadOne", root); on.exit(try(e2e_stop_driver(d)))
    zzImport(d, x); zzDesign(d, x, list(c("trt", "ctl")), sum = FALSE); zzQc(d); zzNorm(d)
    f <- file.path(p$source, "notes 10:30.txt"); writeLines("x", f)
    zzTab(d, "norm"); press <- function(tag) { e2e_click_testid(d, "trx-norm-export-session", timeout = zzT); Sys.sleep(8); e2e_wait_for_idle(d, timeout = zzT); zzNotes(d, tag) }
    press("DEAD export with a colon file"); unlink(f); press("DEAD export after the file is gone")
    da <- function(tag) { zzTab(d, "de"); Sys.sleep(2); e2e_click_testid(d, "trx-da-run", timeout = zzT); Sys.sleep(30); e2e_wait_for_idle(d, timeout = zzT); zzNotes(d, tag); zzStatus(d, tag) }
    da("DEAD run DA"); writeLines("x", f); zzTab(d, "norm"); press("DEAD export with the file back"); unlink(f)
    e2e_click_testid(d, "trx-norm-run", timeout = zzT); Sys.sleep(15); e2e_wait_for_idle(d, timeout = zzT); zzNotes(d, "DEAD normalise again"); zzStatus(d, "DEAD normalise again"); press("DEAD export after normalising again"); da("DEAD run DA again")
  }); expect_true(TRUE) })
