library(testthat)
source(testthat::test_path("zzs.R"), local = TRUE)
test_that("ZZS lfq-overwrite", { a <- zsApp("lfq-overwrite", "prot_lfq", "KO_vs_WT"); local({
  d <- prep(); state(d, "1. exported"); files("after the export"); look("first export")
  part("1", { da(d, "1. analysis"); copy(d, "1. copy", save = TRUE); keep <- file.path(root, basename(pointer())); say("   session file kept outside the project: ", file.copy(file.path(p$source_dir, pointer()), keep)) })
  part("2", { d <- start(project = "one", overwrite = TRUE); say("   the overwritten project holds: ", paste(list.files(p$source_dir), collapse = ", ")); loading(d, "2. the kept session in the overwritten project,", keep); state(d, "2. right after the load, nothing pressed", TRUE) })
  part("3", { d <- empty("3.", keep) })
}, envir = new.env(parent = a)); expect_true(TRUE) })
