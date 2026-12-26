library(testthat)
source(testthat::test_path("zzs.R"), local = TRUE)
test_that("ZZS limpa-none-one", { a <- zsApp("limpa-none-one", "prot_dia_limpa", character(0)); local({
  d <- prep(); state(d, "1. exported"); files("after the export"); look("first export")
  part("1", { da(d, "1. analysis of every pair"); go(d, "session_summary"); act(d, "save_workflow_args"); files("after a save"); look("first save", "first export") })
  part("2", { change(d, "HET_vs_WT", "2. one comparison saved"); da(d, "2. analysis"); typed(d, "KO_vs_WT"); copy(d, "2. copy (older files are there)", save = TRUE); files("after the refused copy"); look("second save", "first save") })
  part("3", { d <- start(TRUE); loading(d, "3. closed and reopened,"); state(d, "3. right after the load, nothing pressed", TRUE); da(d, "3. analysis") })
  part("4", { d <- empty("4."); da(d, "4. analysis in the new project"); copy(d, "4. copy", save = TRUE, rep = TRUE) })
}, envir = new.env(parent = a)); expect_true(TRUE) })
