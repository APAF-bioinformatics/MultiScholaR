library(testthat)
source(testthat::test_path("zzs.R"), local = TRUE)
test_that("ZZS lfq-copyonly", { a <- zsApp("lfq-copyonly", "prot_lfq", "KO_vs_WT"); local({
  d <- prep(); state(d, "1. exported"); files("after the export"); look("first export")
  part("1", { da(d, "1. analysis"); copy(d, "1. copy", save = TRUE); files("after the first copy") })
  part("2", { change(d, c("KO_vs_WT", "HET_vs_WT"), "2. a comparison added and saved, no analysis"); copy(d, "2. copy only"); files("after copy only") })
  part("3", { d <- start(TRUE); loading(d, "3. closed and reopened,"); state(d, "3. right after the load, nothing pressed", TRUE) })
}, envir = new.env(parent = a)); expect_true(TRUE) })
