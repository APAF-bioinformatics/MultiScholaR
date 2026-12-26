library(testthat)
source(testthat::test_path("zzs.R"), local = TRUE)
test_that("ZZS tmt-nocopy-removed", { a <- zsApp("tmt-nocopy-removed", "prot_tmt", "KO_vs_WT"); local({
  d <- prep(); state(d, "1. exported"); files("after the export"); look("first export")
  part("1", { change(d, character(0), "1. every comparison removed"); da(d, "1. analysis"); files("closed without Copy") })
  part("2", { d <- start(TRUE); loading(d, "2. closed and reopened,"); state(d, "2. right after the load, nothing pressed"); files("after the refusal") })
  part("3", { d <- empty("3."); change(d, character(0), "3. every comparison removed again there"); da(d, "3. analysis in the new project") })
  part("4", { stop_app(); use("one"); from <- base; use("moved"); say("   the project folder renamed: ", file.rename(from, base)); d <- start(TRUE, "moved"); loading(d, "4. the first project, renamed,"); state(d, "4. right after the load, nothing pressed", TRUE); da(d, "4. analysis") })
}, envir = new.env(parent = a)); expect_true(TRUE) })
