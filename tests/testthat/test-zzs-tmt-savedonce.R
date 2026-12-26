library(testthat)
source(testthat::test_path("zzs.R"), local = TRUE)
test_that("ZZS tmt-savedonce", { a <- zsApp("tmt-savedonce", "prot_tmt", "KO_vs_WT"); local({
  d <- prep(); files("after the export")
  part("1", { da(d, "1. analysis"); copy(d, "1. copy", save = TRUE); files("after the first copy"); look("first copy") })
  part("2", { change(d, c("KO_vs_WT", "HET_vs_WT"), "2. a comparison added and saved"); da(d, "2. analysis"); copy(d, "2. copy, Save not pressed again"); files("after the second copy"); look("second copy", "first copy"); go(d, "session_summary"); act(d, "save_workflow_args"); files("after Save alone"); look("after Save alone", "first copy"); copy(d, "2. copy after that Save"); files("after the last copy") })
  part("3", { d <- start(TRUE); loading(d, "3. closed and reopened,"); state(d, "3. right after the load, nothing pressed", TRUE) })
}, envir = new.env(parent = a)); expect_true(TRUE) })
