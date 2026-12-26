library(testthat)
source(testthat::test_path("zzs.R"), local = TRUE)
test_that("ZZS dia-exportagain", { a <- zsApp("dia-exportagain", "prot_dia", "KO_vs_WT"); local({
  d <- prep(); files("after the export")
  press <- function(tag) { go(d, "normalization"); clear(d); e2e_click_testid(d, "prot-norm-export-session", timeout = T); Sys.sleep(20); e2e_wait_for_idle(d, timeout = T); say("   ", tag, " export again said: ", substr(peek(d), 1, 500)); files(tag) }
  part("1", { da(d, "1. analysis"); change(d, "HET_vs_WT", "1. another comparison saved"); press("1.") })
  part("2", { d <- start(TRUE); loading(d, "2. closed and reopened,"); state(d, "2. right after the load, nothing pressed", TRUE) })
  part("3", { change(d, c("HET_vs_WT", "KO_vs_HET"), "3. second day, a comparison added"); da(d, "3. analysis"); typed(d, "WT_vs_KO"); press("3."); d <- start(TRUE); loading(d, "3. closed and reopened,"); state(d, "3. right after the load, nothing pressed", TRUE) })
}, envir = new.env(parent = a)); expect_true(TRUE) })
