library(testthat)
source(testthat::test_path("zzs.R"), local = TRUE)
test_that("ZZS lfq-other", { a <- zsApp("lfq-other", "prot_lfq", "KO_vs_WT"); local({
  d <- prep(); state(d, "1. exported"); files("after the export"); look("first export")
  part("1", { change(d, "WT_vs_HET", "1. another comparison saved"); da(d, "1. analysis"); copy(d, "1. copy without Save Workflow Arguments"); copy(d, "1. copy", save = TRUE); files("after the copy"); look("copy", "first export"); loading(d, "1. the same session in the same window"); state(d, "1. right after that load", TRUE); files("after that load") })
  part("2", { d <- start(TRUE); loading(d, "2. closed and reopened,"); state(d, "2. right after the load, nothing pressed", TRUE); da(d, "2. analysis") })
  part("3", { stop_app(); from <- base; use("moved"); say("   the project folder renamed: ", file.rename(from, base)); d <- start(TRUE, "moved"); loading(d, "3. the renamed project,"); state(d, "3. right after the load, nothing pressed", TRUE); da(d, "3. analysis") })
}, envir = new.env(parent = a)); expect_true(TRUE) })
